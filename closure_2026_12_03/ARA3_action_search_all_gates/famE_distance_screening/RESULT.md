**Family E, both footings (canonical and alt read the same words): E1 BDE11 (Galileon k-mouflage, r_V ~ M^(1/4)): G0 PASSES, G1 FAILS, G2 NOT EVALUATED; killed at G1. E1c cubic Galileon (r_V ~ M^(1/3)): G0 PASSES, G1 FAILS, G2 PASSES; killed at G1. E2 k-mouflage (r_K ~ M^(1/2)): G0 PASSES, G1 FAILS, G2 FAILS; killed at G1. E3a Newtonian-field key, the lead's (*)-form (r_s ~ M^(1/2)): G0 FAILS, G1 PASSES for r_s(Sun) >= 199 / 89 / 27 AU (n = 3/2, 2, 4), G2 FAILS; killed at G0. E3b the same key as a real action: G0 PASSES, G1 FAILS, G2 NOT EVALUATED; killed at G1. No member has a window where G1 and G2 both pass.**

# ARA3 family E: a second field screened around each mass

> The registered DR4 wide-binary label is UNDECIDED on both footings (FAMILIES.md, 21:55 UTC). Nothing here reads it as a pass
> or a fail; G15 reads NOT DECIDED for every member. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. This lane
> adopts nothing, commits nothing and wrote only into this folder. A report is a claim: every number below is printed by a
> script in this folder with its own checks and a planted twin. Literature reads are PROVISIONAL.

## The answer to the core question

**No family-E screen suppresses the externally sourced l = 2 tide at Saturn while leaving the wide-binary boost and a healthy
action in place.** The tide that comes with Arm A's boost is made at 0.3-3 r_M. A screen at r_s << 0.3 r_M only changes how
the tide continues inward. That depends on the stiffness of the scalar's perturbation operator around the Sun, radial
(Z_rr) against tangential (Z_perp). A mode f(r) P_l then obeys (r^2 Z_rr f')' = l(l+1) Z_perp f. Three outcomes:

1. **Self-keyed screens (cubic Galileon, k-mouflage) are radially stiffer than tangentially, and the tide is ENHANCED inside.**
   - Galileon, exact background (sympy): Z_rr = sqrt(1 + x^3), Z_perp = (1 + x^3/4)/sqrt(1 + x^3), with x = r_V/r. Deep inside,
     Z_perp/Z_rr = 1/4.
   - The tensor is divergence-free, so a uniform field passes exactly (l = 1: p = 1). The tide goes as r^(3/2): its coefficient
     rises as (r_V/r)^(1/2).
   - Lemma (e2 T4): if the uniform field passes (p1 = 1) and the stiffness grows inward as r^-n with 0 < n < 2, then
     p2 = [n - 1 + sqrt(n^2 - 14 n + 25)]/2 < 2.
   - **The lead's steer is right only for an isotropic stiffness.** p(p + 1 - n) = 6 gives a suppression (r/r_V)^0.712 at
     n = 3/2. The Galileon is anisotropic and gives p = 3/2 instead. The twin that makes the Galileon isotropic reproduces the
     steer and fails check T1d.
2. **BDE11's curvature-keyed term is not elliptic inside its screen.**
   - Deep inside, A_perp = -A_rr/2. Two routes agree: the jet symbol (e1 B2a) and the second variation in spherical
     coordinates (e0 A5).
   - The l = 2 exponents are 1 +- i sqrt(2): no real power law. The envelope goes as r^1, so the tidal coefficient grows as
     r_V/r and oscillates in ln r.
   - With Z00 = |p| > 0, this is a gradient instability inside 1.23 r_V. With the Galactic scalar gradient included, the
     symbol at Saturn is indefinite in 100 % of directions for every r_V from 10 to 10,000 AU, on both footings.
3. **An externally keyed isotropic screen (E3) suppresses the tide in the scalar, but suppresses the uniform field with it**
   (p1 = 1.686 at n = 3/2). What happens next depends on whether the theory has an action:
   - **With an action (E3b), momentum conservation sends the force through the key field, and the tide comes with it.**
     - The physical tide at the planets is 1.09-1.56 times the unscreened one, for n = 3/2, 2, 4 and r_s = 10-3000 AU.
     - It does not depend on the anomaly coupling (alpha = 1 against 0.01: ratio 0.981, T5).
     - The uniform field reaches the solar surface whole: 0.99999 (T7).
   - **Without an action (E3a, the (*)-form), there is no momentum conservation.** Each star sits at the centre of its own
     screen. The companion's anomaly reaches it multiplied by the l = 1 transfer at the stellar surface, 1e-3 to 1e-14, so
     wide binaries read Newtonian.

## Members, actions, static limits (G0)

- **E1, BDE11.** Babichev, Deffayet & Esposito-Farese, PRD 84, 061502(R) (2011), arXiv:1106.2538, read at the arXiv HTML
  (PROVISIONAL).
  - The action:

        S = (c^3/4 pi G) Int sqrt(-g) [R/4 - (eps/2) s - (c^2/3 a0) s sqrt|s|
            - (k/3) eps^{abcd} eps^{mnrs} phi_a phi_m phi_{;bn} R_{cdrs}] + S_m[e^{-2phi} g - 2 sinh(2phi) U U],   s = (d phi)^2.

  - The screening radius is r_V = (8 k G M a0)^(1/4)/c, so p = 1/4. Inside it, phi' = r/sqrt(8k), independent of M. The
    published k is about (100 kpc)^4, which puts the Sun's r_V near 40 kAU, about 5 r_M.
  - **Static limit derived** (e0): the 4D Galileon term reduces exactly to 4 x l(phi; Hess Psi), with
    l = -|p|^2 (H:e) + 2 p.H.e.p - tr H p.e.p. The spherical flux is the published eq. (8),
    4 k r_s phi'^2/r^2 + r^2 c^2 phi'^2/a0 + eps r^2 phi', with no sign adjusted. The Euler-Lagrange equation is second order.
  - Kernel: the MOND term gives nu = 1 + y^-1/2, not Arm A's.
  - **Arm A's nu_RAR has no single-valued kinetic function in this two-field form:** x_phi = y(nu - 1) peaks at y = 2.54,
    x = 0.648 (the family F question).
  - The disformal vector U must be dynamical for general covariance.
- **E1c, flat cubic Galileon on the anomaly scalar.** L3 = -(1/Lambda^3)(d pi)^2 box pi, Horndeski G3; p = 1/3. The record's
  class R2a (CT2), graded there for a planet tail with another kernel; the new finding is the enhanced external tide.
- **E2, k-mouflage**, with K'(X) = 1 + (X/X_K)^m for m = 1, 2, 4; p = 1/2. The record's class R2c ("it is AQUAL"). The new
  finding: the tide is enhanced (p2 = 1.59 / 1.44 for m = 1 / 2), and only 0.60 / 0.43 / 0.27 of a uniform field reaches the
  Sun.
- **E3, a Newtonian-field key**, Z = 1 + (|grad Phi_N|/g_s)^(n/2) = 1 + (r_s/r)^n, isotropic; p = 1/2.
  - **E3a, the (*)-form** the lead specified: div[mu grad Phi + Z_s grad phi] = 4 pi G rho. **No action (e0b):** with
    Z_s' != 0, the Helmholtz conditions force the combining matrix to be singular. The constant-Z control flips that.
  - **E3b, the variational version**: L = -(1/8 pi G)[|grad Psi|^2 + (1 + Z(|grad Psi|^2/g_s^2)) |grad phi|^2] - rho(Psi + alpha phi).
    The key can equally be a separate scalar; the re-injection does not depend on the coupling (T5).

## G1, the Solar-System quadrupole

- **Two independent calculations.**
  - The 2-D solve (e3) is ARA2's finite-volume AQUAL solver, copied and extended. The unknown is the anomaly field, Phi_N is
    analytic, the member's screen tensor sits on the anomaly, the inner boundary is moved to 2e-4 r_M, and the external field
    enters as the outer boundary.
  - The 1-D transfer (e2) integrates each Legendre mode through the screen and multiplies by ARA2's unscreened Q2.
  - Validation, screen off: |q_zz| = 0.2706 canonical / 0.2290 alt, against ARA2's 0.2705 / 0.2289 (0.05 %). Half
    resolution moves it 1.3 %. Newton gives 0.
  - With the screen on, 2-D against 1-D agree within 1.0 % for 21 runs with r_s <= 0.04 r_M.
- **Gate value.** |Q2| = T2 x |Q2(Arm A)|. T2 is the larger of the force and potential ratios, taken as the maximum over Mars,
  Jupiter and Saturn. The ceiling is Park 2026 two sigma, 5.2e-27 s^-2, at the primary field 1.778e-10 m/s^2.

| member | Q2 / Park at the primary field, r_s = 1-3000 AU (canonical / alt) | G1 |
|---|---|---|
| E1 BDE11 | no elliptic static solution inside 1.23 r_V; the tide is not suppressed | FAILS |
| E1c Galileon | 6.48 / 7.28 at r_V = 1 AU, rising to 284 / 319 at r_V = 3000 AU; never below Arm A's 6.13 / 6.89 | FAILS |
| E2 k-mouflage, m = 1 / 2 / 4 | minimum 6.17 / 6.16 / 6.15; 23.7-541 at r_K = 100-3000 AU | FAILS |
| E3a, n = 3/2 | 0.666 / 0.749 at 300 AU; passes for r_s >= 199 AU (2-D: 0.660 / 0.741) | PASSES |
| E3a, n = 2 | 0.793 / 0.891 at 100 AU; passes for r_s >= 89 AU (2-D: 0.800 / 0.900) | PASSES |
| E3a, n = 4 | passes for r_s >= 27 AU | PASSES |
| E3b, any n, 10-3000 AU | 8.0-9.6 / 9.0-10.8 (the key re-injects the tide) | FAILS |

The other two external fields (2.078e-10 and 2.32e-10) only raise Arm A's base, to 6.98-8.69x, and are in e2_transfer_1d.json.

## G2, wide binaries, through the frozen estimator

- **Estimator.** Amendment 10's PART D is mirrored with this lane's own AQUAL tables and the frozen pipeline (read-only). The
  two-body f_tm(y) is recomputed: 1.595 / 1.679 / 1.739 / 1.694 / 1.409.
- **V1 validation.** Arm A unscreened gives 1.1614 / 1.1814 canonical and 1.1917 / 1.2267 alt: the band anchors, within the
  fit grid's 0.0025 step.
- **Twin.** With the angle origin flipped, the alt anchors move to 1.1867 / 1.2042 and V1 fails. On canonical it stays within
  0.005, so this twin bites on alt only.

| member (screen) | canonical tm / corrected | alt tm / corrected | G2 |
|---|---|---|---|
| E1c, r_V = 300 or 1000 AU (uniform field passes exactly) | 1.1564 / 1.1814 | 1.1917 / 1.2267 | PASSES |
| E2, m = 1, r_K = 100 AU (0.60 of a uniform field reaches each star) | 1.0964 / 1.1139 | 1.1242 / 1.1392 | FAILS |
| E3a, n = 3/2, r_s = 300 AU | 1.0014 / 1.0014 | 0.9992 / 0.9992 | FAILS (Newtonian) |
| E3a, n = 2, r_s = 100 AU | 1.0014 / 0.9989 | 0.9967 / 1.0017 | FAILS (Newtonian) |

- E1 BDE11 and E3b read NOT EVALUATED. Their far-field kernel is not Arm A's and was not built. For E3b, nu_RAR would need the
  key to switch on at y = 2.54 (0.63 r_M), inside the phantom region.
- The E2 and E3a rows are the (*)-form. A variational E2 keeps the binaries' boost but fails the Solar System another way: the
  Sun falls with the whole field and the planets with 0.60 of it.
- The rule used: PASSES iff the member's [total-mass, corrected] interval overlaps the band on both footings. The midpoint rule
  gives the same words.

**POST HOC, information only** (ARA5's catalogue-pair route on the 7,416 DR4 pairs; statistical errors only; no registered
weight; no screen tuned to the bins):

| member | r_b in 7 bins | chi2_0 (canonical / alt) |
|---|---|---|
| E1c Galileon | same as Arm A | 30.6 / 62.2 |
| E2 k-mouflage | 0.025 to 0.092 | 3.8 / 10.2 |
| E3a, the only G1-passing window | r_b = 0 in every bin, Newton | 27.6 (p 2.6e-4); 5.1 with a contamination factor c = 1.044 |

- Arm A itself reads 30.6 / 62.2 here. This uses AQUAL tables; ARA5's QUMOND M1 gave 37.5 / 74.5.
- **Plainly: E3a's G1-passing window reads as Newton in the bins.** Taken at face value with no offset, the bins disfavour it.
- Mass exponents, carried as AST1 asked: p = 1/4 (BDE11), 1/3 (Galileon), 1/2 (k-mouflage and E3). AST1 puts 1/4 and 1/3 where
  FN6's seal reads EXCLUDED on canonical.

## G6 and galaxies (after the core calculation)

- **Outer globular clusters are unscreened for every member.**
  - This holds at every Sun screen radius scanned (27-1000 AU), on D10's own cluster data (Upsilon_V 1.6).
  - The screen strength at r_hl for Pal 4 and Pal 14 is 1.4e-3 to 4.5e-18 of what screening needs.
  - The general reason: a screen that leaves 2-kAU pairs unscreened also leaves clusters unscreened, because clusters are
    less dense and less accelerated.
- **So G6 is the unscreened law's row.**
  - D10's line: "AQUAL (L★ = 0) is excluded in all 18 cells (Δχ² 4.9–22.8)."
  - The sibling lane `gateG6_outer_globulars` (a claim, not re-run here): Arm A FAILS on both footings, 9 of 9 cells, dchi2
    4.83-20.79 / 6.12-22.66, not robust in the P2 E_hi cell.
  - G6 therefore reads FAILS for every member that reaches it.
- **Galaxies: no member screens a MOND region.** Every screen stays inside 0.1 r_M for a 1e7 Msun dSph up to a 6e10 Msun disc.
  Rotation curves keep the unscreened law.

## G4, G5, G8 (derived here unless marked)

- **G4, tensor speed.**
  - E1c: PASSES. The cubic term does not enter the tensor sector (PROVISIONAL: Creminelli & Vernizzi, PRL 119, 251302 (2017):
    only quartic and quintic terms are constrained).
  - E2 and E3: PASS (minimally coupled scalars).
  - BDE11: NOT EVALUATED. Its curvature term is quintic-class. The estimate is |c_T - 1| ~ k (H/c)^4 (phi-dot/H)^3, about
    2e-17. With the disformal photon metric, the GW-against-light Shapiro delay is the open test (Boran et al. 2018,
    arXiv:1710.06168, PROVISIONAL).
- **G5, lensing.**
  - BDE11's disformal coupling gives g~_00 = -(1 + 2(Psi + phi)) and g~_ij = (1 - 2(Psi + phi)) delta: one potential, PASSES.
  - With a purely conformal coupling (E1c, E2, E3 as written), light is blind to phi: FAILS. Each passes only with a
    TeVeS/AeST-type disformal completion.
- **G8, health.**
  - BDE11 FAILS: an angular gradient instability inside 1.23 r_V.
  - E1c FAILS H3: no ghost (Z_tt = (3/4) x^1.5 > 0), but radial c_r^2 goes to 4/3 deep inside and is 1 + x^3/2 far out
    (superluminal; NRT 2009, arXiv:0811.2197, PROVISIONAL).
  - E2 FAILS H3: c_r^2 goes to 1 + 2m = 3, 5, 9.
  - E3b H1/H2: the radial kinetic matrix is positive definite (minimum eigenvalue 0.82 / 0.72 / 0.015 for n = 3/2, 2, 4).
    H3 is NOT EVALUATED.
  - E3a has no action, so its health is NOT EVALUATED.

## Checks and twins (all scripts exit 0 on the main run; every twin but one bites)

- `e0_bde_static.py`: 8/8. The twin (middle coefficient of l set to 1) fails A1 and A2.
- `e0b_no_action_star_form.py`: PASS. The --twin control with constant Z flips the conclusion.
- `e1_bde_operator.py`: 3/3. The twin fails B1, with residual 0.25.
- `e2_transfer_1d.py`: 15/15. The twin (Galileon made isotropic) fails T1d.
- `e3_q2_2d.py`: 5/5. The twin (no transverse screen stiffness) fails C4: off by a factor of 72.
  - A first twin, the wrong inner Dirichlet-to-Neumann exponents, did NOT bite. An inner-boundary error only excites the
    singular inner solution, which dies before Saturn.
- `e4_wb_gamma.py`: 1/1. The twin fails V1 (on alt).
- `e5_health_scaling.py`: 2/2. The twin fails S1 and S2.
- `e6_collect.py` writes `famE_numbers.json` and refuses to run if any script's checks failed.

Not done:
- The full nonlinear 2-D BDE11 solve. It is ill-posed where its symbol is indefinite.
- E3b's far-field kernel.
- The variational members' own far-field EFE.
  - Their tide at 0.3-3 r_M was taken as Arm A's: the tide that the wide-binary boost carries.
  - Inside the screen, T2 >= 1 (E1c, E2, E3b) means Q2 >= the far tide whatever its size.

## Reproduce (from the repository root; single process, about 3 minutes in all)

    D=closure_2026_12_03/ARA3_action_search_all_gates/famE_distance_screening
    OMP_NUM_THREADS=1 nice -n 10 python3 $D/e0_bde_static.py > $D/e0_bde_static.out
    OMP_NUM_THREADS=1 nice -n 10 python3 $D/e0b_no_action_star_form.py > $D/e0b_no_action_star_form.out
    OMP_NUM_THREADS=1 nice -n 10 python3 $D/e1_bde_operator.py > $D/e1_bde_operator.out
    OMP_NUM_THREADS=1 nice -n 10 python3 $D/e2_transfer_1d.py > $D/e2_transfer_1d.out
    OMP_NUM_THREADS=1 nice -n 10 python3 -W ignore $D/e3_q2_2d.py > $D/e3_q2_2d.out
    OMP_NUM_THREADS=1 nice -n 10 python3 -W ignore $D/e4_wb_gamma.py > $D/e4_wb_gamma.out
    OMP_NUM_THREADS=1 nice -n 10 python3 $D/e5_health_scaling.py > $D/e5_health_scaling.out
    python3 $D/e6_collect.py
    # twins: add --twin to e0, e1, e2, e4, e5; e3 twin: --twin --quick; e0b control: --twin
