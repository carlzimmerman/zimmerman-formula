**(iii) No: the khronon's non-stationary response does not break the lock, because what dominates it is the bulk motion of the Sun and of every wide binary through the khronon (at least 220 km/s, about 630-660 times the khronon's own response speed of 0.33-0.35 km/s), and for ARA2's couplings (beta = lambda = 0) that motion strips the phantom density from both alike: the moving Sun's |Q2| drops to at most 1.3e-2 of the Park bound (G1 would read PASSES; the gate's own second calculation is not done here, so as a gate row it stays NOT EVALUATED), while moving binaries keep at most 1.4e-4 of Arm A's static boost and read Newtonian (G2 FAILS); so no Cassini-safe static kernel can gain an in-band orbital boost this way, and ARA2's row W (Arm A's band) holds only for systems at rest in the khronon frame to within about 0.3 km/s, which real wide binaries are not.**

# ARA3 family N -- the khronon's non-stationary response (systems at rest, moving, orbiting)

Status: lane of ARA3 (`../FROZEN_CRITERIA.md`, commit 3b1e61673c), family N. The Gaia DR4 wide-binary fit carried no
registered label when this was written. Part 5 compares with ARA5's DR4 shape test: POST HOC, information only, beside
the frozen gates, never a gate. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
Nothing committed by this lane. Literature look-ups are PROVISIONAL (arXiv abstract and HTML pages, read through a
summarising fetch).

## 1. The slow-motion equations with the khronon perturbation (task i) -- `n1_nr_limit.py`

ARA2's action, with the khronon written as tau = t + sigma(t, x)/c^2 instead of tau = t, gives at Newtonian order
(sympy, exact residuals; the same system as Flanagan 2023, arXiv:2302.14846, eqs. 18-25, where sigma is called pi, and
Blanchet & Skordis 2024, arXiv:2404.06584, eqs. 17, 27, 30):

    Xi = Phi - d_t sigma + |grad sigma|^2 / 2                     (ln N = Xi/c^2 + O(c^-4); checks A1, A2)
    c^2 A_i = d_i Xi + O(c^-2)                                     (acceleration of the khronon normal; check B2)
    L = [ -|grad Phi|^2 + K(|grad Xi|^2) ] / (8 pi G) - rho Phi,   K' = 1 - mu  (Arm A's AQUAL mu; checks C3, C4)
    lap Phi = 4 pi G (rho + rho_T),   4 pi G rho_T = div[ (1 - mu) grad Xi ]                     (check C1)
    d_t rho_T + div(rho_T v_T) = 0,   v_T = -grad sigma                                           (check C2)

So the phantom density rho_T is a conserved charge carried by the khronon's own flow v_T, and the khronon fluid obeys
Dv_T/Dt = grad Xi - grad Phi. Consequences, each an exact check:
- **D** At sigma = 0 the Phi equation is ARA2's AQUAL law div[mu grad Phi] = 4 pi G rho; this solves the sigma equation
  only when nothing depends on time (D2, D3). This is the "sigma = 0 only for stationary systems" of Blanchet & Skordis
  2024, Sec. 3.2.5-3.2.7.
- **E** The system is Galilean-covariant: x' = x - V t, sigma' = sigma + V.x' + V^2 t/2 leaves Xi unchanged, and
  v_T' = v_T - V.
- **(i)(a) Source moving at constant V relative to the khronon (F, G).** A phantom pattern rho_T(x - V t) obeys the
  continuity equation only if the khronon flow equals V wherever grad rho_T != 0 (F1). So the static (AQUAL) solution,
  boosted, is a solution only when the khronon comoves with the source. When it does not, the steady solution in the
  source's frame carries the upstream charge along streamlines. On the geodesic branch (grad Xi = 0: the khronon normal
  falls freely, d_t sigma = Phi + |grad sigma|^2/2), rho_T = 0 and the Phi equation is exactly Newton's, for any
  source motion (G1, G2). For a source moving at V through uncharged khronon, the steady solution is Newton exactly.
  With ambient charge, it is Newton plus that charge and its gravitational wake.
- **(i)(b) Circular binary.** For a pattern rotating rigidly at Omega, the khronon equation in the rotating frame is
  div[rho_T (v_T - Omega x r)] = 0, with Xi = Phi + (Omega x r).grad sigma + |grad sigma|^2/2. sigma = 0 is not a
  solution unless rho_T is axisymmetric about Omega, which a binary's phantom is not. This is Flanagan's Sec. V elliptic
  problem; it gives sigma ~ Omega s^2 and corrections of order v_orb^2 ~ Phi, so order unity. For a binary whose centre
  of mass moves at V, the problem has two scales: the bulk flow at V, plus rotation at v_orb/V < 5e-3 (n3 R2).
- **H** v_T = -grad sigma has no curl. An axisymmetric single-valued sigma has v_phi = 0, so the khronon cannot
  co-rotate with the Galactic disc. In an axisymmetric Galaxy every disc star moves through the khronon at least at its
  azimuthal speed, about 220 km/s, the record's frozen value (`rebuild_2026_10_22/AS3_ppn_and_khronon_scalar/README.md`
  line 41; AZ37). For a non-axisymmetric flow the circulation around the solar circle is still zero.

## 2. How fast the khronon charge can respond -- `n2_linear_response.py`

Linear response in a uniform background (local WKB, with rho_T0 held fixed). The khronon is at rest, with uniform
acceleration A0 and charge rho0:

    delta rho_T = [ m/(1 - m) ] * w_p^2 / (w_p^2 - omega^2) * delta rho_b,   w_p^2 = 4 pi G rho0 (1 - m)/m,
    m(khat) = (1 - mu) across the field,  f'(x) = 1 - mu (1 + L) along it        (L1, W0)

- The static limit omega -> 0 reproduces, independently, the linear response of ARA2's operator
  div[mu (I + L e e) grad] (L2). The twin that drops the K'' term fails this check.
- With rho0 -> 0 at fixed omega != 0, delta rho_T -> 0 (L3). A source moving through uncharged khronon carries no
  phantom. The record found the same mechanism for v9/AeST in AS3 (line 33: "a conserved, transported charge with zero
  sound speed ... A source moving through the aether leaves its charge behind") and for v3s at beta = 0 in X15 (S0-5).
- Free modes exist only at omega^2 = w_p^2, independent of k: the sound speed is zero (L4). The same frequency follows
  from the quadratic action with Phi eliminated, Flanagan's linearised eq. 31 (L5).
- On the static isolated halo, in deep MOND, w_perp^2 -> G M/r^3 and w_par^2 -> 2 G M/r^3 (W1). The khronon responds
  at the local orbital rate, so its response speed is about sqrt(G M/r). At r_M this is (G M_sun a0)^(1/4) = 333.9 m/s
  (canonical) and 350.1 m/s (alt).
- In the Galactic field (x_e = 1.8995 / 1.5718) both m lie in (0, 1) (W4). The kernel values agree with ARA2's
  `q2_aqual_new.json` (mu_e 0.6787 / 0.6304, L_e 0.3675 / 0.4120; n3 M0).

## 3. The moving Sun and moving binaries (task ii) -- `n3_moving_sun_binaries.py`

Transfer model (reduced): each element of the medium is an oscillator driven by the passing star, with the impulse
response checked against a direct ODE integration (C3). A star moving at v leaves a line charge chi M (w_p/v)
sin(w_p d/v) behind it. The orientation-averaged pull at separation s is the charge inside s, by Gauss's theorem, and
equals a direct quadrature (C1): T = 1 - cos(eps), eps = w_p s / v, so T ~ eps^2/2 when the star outruns the medium
(C2).

Two choices of w_p:
- AMBIENT: self-consistent for the moving branch. It uses the local charge at most 0.1 Msun/pc^3 (the record's upper
  local density, AS3 line 41) and the Galactic-field m.
- GENEROUS: the static halo's own rate sqrt(2 G M/r^3) max(1, (g_N/a0)^(1/4)). This is an upper bound on how fast a
  star's khronon could respond at all.

Speeds through the khronon: at least 220 km/s (H above), and 369.82 km/s for the CMB frame (PROVISIONAL). The Mach
number against (G M_sun a0)^(1/4) is 659 / 628 at 220 km/s and 1108 / 1056 at 369.8 km/s (canonical / alt).

**(ii)(a) Moving Sun, Q2.**

| footing | static \|Q2\| (ARA2) | moving, remnant of the static phantom (generous T x 10) | ambient charge + wake (<= 10 x 4 pi G rho_amb) | moving total | / Park 5.2e-27 |
|---|---|---|---|---|---|
| canonical | 3.189e-26 (6.13x) | <= 8.2e-30 | <= 5.7e-29 | <= 6.5e-29 s^-2 | 0.012 |
| alt | 3.585e-26 (6.89x) | <= 1.0e-29 | <= 5.7e-29 | <= 6.7e-29 s^-2 | 0.013 |

The factors of 10 cover the log and angle factors of the anisotropic part and the focusing wake. They are estimates
with stated margins, not a solver result. The static 6.13x / 6.89x describes only a Sun at rest in the khronon frame.

**(ii)(b) Moving wide binaries.** The relative-force boost is lower than the static kernel's, by the transfer factor
T in every registered bin. Its upper bound comes from the generous rate at 220 km/s, over 1.0-2.5 Msun and both bin
edges:

| bin (kAU) | T generous (220 km/s) | T ambient (220 km/s) | T generous (10 km/s) | r_b static Arm A (can / alt, ARA5 M1) | r_b moving <= (can / alt) |
|---|---|---|---|---|---|
| 2-3 | 1.44e-4 | 1.5e-10 | 6.9e-2 | +0.043 / +0.054 | 6.2e-6 / 7.1e-6 |
| 3-5 | 6.41e-5 | 4.2e-10 | 3.1e-2 | +0.089 / +0.109 | 5.7e-6 / 6.4e-6 |
| 5-7 | 2.31e-5 | 8.3e-10 | 1.1e-2 | +0.135 / +0.166 | 3.1e-6 / 3.5e-6 |
| 7-10 | 1.18e-5 | 1.7e-9 | 5.7e-3 | +0.151 / +0.186 | 1.8e-6 / 2.0e-6 |
| 10-15 | 5.77e-6 | 3.8e-9 | 2.8e-3 | +0.157 / +0.195 | 9.1e-7 / 1.0e-6 |
| 15-20 | 3.06e-6 | 6.8e-9 | 1.5e-3 | +0.155 / +0.193 | 4.7e-7 / 5.9e-7 |
| 20-30 | 2.29e-6 | 1.5e-8 | 1.1e-3 | +0.157 / +0.194 | 3.6e-7 / 4.5e-7 |

The direction is toward Newton, by essentially the whole static boost. Through the frozen estimator, Newton gives
gamma_inf 0.9937 (ARA5 K1b), outside Arm A's band.

## 4. Gates touched (task iii)

- **G2 FAILS for ARA2's couplings (beta = lambda = 0).** Moving binaries keep at most 1.4e-4 of the static boost.
  Arm A's band needs at least 0.890 (canonical) or 0.846 (alt) of it, even on the most lenient reading (n3 X1).
- **G1 for the moving Sun:** at most 1.3e-2 of the Park bound by this lane's estimate. G1's rule asks for the family's
  own solver plus an independent second calculation, neither done here, so as a gate row it stays NOT EVALUATED. It
  does not matter for the verdict, because G2 FAILS.
- **The Sun at rest in the khronon instead** (the only way to keep the static Q2): G1 FAILS (6.13x / 6.89x, ARA2). The
  binaries, whose velocities relative to the Sun scatter by tens of km/s (10 km/s is taken as a conservative floor;
  local-disc dispersions are 20-40 km/s, PROVISIONAL), keep at most 6.9e-2 (2-3 kAU) down to 1.1e-3 (20-30 kAU) of
  their boost: G2 FAILS as well.
- **No common transfer factor can work (any khronon couplings).** One factor T multiplying both Q2 and the boost would
  have to satisfy T <= 0.163 / 0.145 (G1) and T >= 0.890 / 0.846 (G2) at once, and those windows do not overlap (X1).
  Adding beta, lambda > 0 (K_ij K^ij, K^2) leaves the static limit unchanged, since K_ij = 0 there. It gives the
  khronon a finite sound speed c_s:
  - c_s much greater than v: the static lock holds in the comoving frame (G1 FAILS as in ARA2).
  - c_s much less than v: this lane's result (G2 FAILS).
  - **The transonic window c_s ~ v is NOT EVALUATED.** There the motion reshapes the phantom's angular structure along
    v, not only its amplitude, so X1 does not cover it. A 3D time-dependent solve is needed.
- **Caveat for ARA2's row W:** "Arm A's kernel exactly" is a static-branch statement. For binaries moving through the
  khronon, ARA2's own action predicts Newtonian wide binaries, not Arm A's band. The same applies to ARA2's S3 FAIL: it
  is the at-rest Sun.

## 5. POST HOC, beside the gates: the DR4 binned shape (ARA5, commit d7a7e0faa8, `ara5.json` sha256 76c2d5a34d162363)

Measured r_b by bin: +0.031, +0.029, +0.081, +0.063, +0.073, +0.049, +0.104. The khronon's response moves every bin from
Arm A's static value to about 0:

| | canonical | alt |
|---|---|---|
| change per bin | -0.043, -0.089, -0.135, -0.151, -0.157, -0.155, -0.157 | -0.054, -0.109, -0.166, -0.186, -0.195, -0.193, -0.194 |
| toward / away from the measured value | away, toward, away, toward, toward, toward, away | away, toward, toward, toward, toward, toward, away |
| chi2_0 (7 bins; ARA5's definition) | 37.52 static -> 27.65 moving | 74.56 static -> 27.65 moving |

The moving-khronon prediction is ARA5's M0 Newton row: chi2_0 27.7, or 5.1 with the 4.4 % contamination factor. Its
gamma is +3.0 / +3.4 sigma_fit from gamma-hat. The response overcorrects: the measured small, slowly rising excess lies
between the two. The orbital part of the motion cannot be signed here (section 6). No sentence here says the data
favour or support a theory.

## 6. Not done, and what remains

- **A binary at rest in the khronon (hypothetical): NOT EVALUATED.** Omega/w = 1.55 (across the field) and 1.10 (along
  it) in every bin (n3 R1). That is transonic and close to resonance, so the correction is of order unity, as Flanagan
  2023 Sec. V says. Its sign needs the rotating-frame elliptic solve, not done here. Real binaries are not in this case.
- **No full nonlinear time-dependent solve.** The moving-Sun and moving-binary numbers rest on:
  - the exact steady solution (Newton plus advected ambient charge);
  - the linear WKB response;
  - a reduced oscillator transfer, whose factors of 10 are stated margins.
  The conclusion has 3-5 orders of magnitude of margin in T.
- **Health, reported, not gated.** On the static branch:
  - the longitudinal khronon coefficient f'(x) changes sign at |grad Xi| = x* a0, x* = 3.187 (r = 0.63 r_M for an
    isolated Sun), with w_par^2 < 0 inside (n2 W2, W2b);
  - the linear external-field phantom is negative in a belt across the field (W3), which breaks Flanagan's stability
    condition rho_T0 >= 0 (his eq. 48).
  The moving branch's background has m in (0, 1) (W4); its stability needs rho_amb >= 0, not established. The khronon's
  free fall past each moving star focuses downstream (cf. AZ37's caustics); not resolved here.
- **Wider caveat (not computed).** The charge is conserved and carried by the khronon, so a star's phantom can only be
  assembled from charge already in the khronon; static balance is not formation (FB1, cited in DT2). A galaxy moving
  through the khronon at a speed comparable to its own v_flat (hundreds of km/s) is near Mach 1 in this sense, so G10's
  static rotation-curve law would also pick up order-unity corrections. X15 step 3 found the analogous transonic
  regime for v3s, with Mach measured against that model's khronon sound speed.
- No Lean certificate, no paper, no commit.

## 7. Checks and twins

| script | checks | twin | twin result |
|---|---|---|---|
| `n1_nr_limit.py` | 19/19 PASS (90 s) | T1: wrong sign of \|grad sigma\|^2/2 in Xi | bites (A1, B2, C2, E1 FAIL) |
| `n2_linear_response.py` | 11/11 PASS (1 s) | T2: drop K'' (isotropic M) | bites (L2 FAILS) |
| `n3_moving_sun_binaries.py` | 10/10 PASS (under 1 s) | T3: cos wake in place of sin | bites (C2, C3, W1 FAIL) |

Fixes made after first runs, all before any statement was written (none changes a conclusion):
- n1: C4 first used Y = |A|^2/c^8 (a typo for c^4), and E1 compared two equal sympy Subs forms that it could not
  simplify; E1 now applies the chain rule on plain symbols, with that chain rule checked on an explicit function (E1b).
  Part B was moved to 2+1 dimensions with truncated series, because the 3+1 series did not finish in 8 minutes.
- n3: W2's chi2 first omitted ARA5's model Monte-Carlo error, which ARA5 adds in quadrature (`ara5.py` chi2s); adding it
  reproduces ARA5's 37.47 / 74.47 to within 0.1.
- n3: R2's threshold 2e-3 had been set from a rough estimate; the computed v_orb/220 km/s is 1.3e-3 to 4.2e-3, and the
  threshold is now 5e-3.

## Reproduce (from this folder; each runs in seconds to minutes, single thread)

    OMP_NUM_THREADS=1 nice -n 10 python3 n1_nr_limit.py > n1_nr_limit.out;  python3 n1_nr_limit.py --twin T1 > n1_nr_limit_TWIN_T1.out
    OMP_NUM_THREADS=1 nice -n 10 python3 n2_linear_response.py > n2_linear_response.out;  python3 n2_linear_response.py --twin T2 > n2_linear_response_TWIN_T2.out
    OMP_NUM_THREADS=1 nice -n 10 python3 n3_moving_sun_binaries.py > n3_moving_sun_binaries.out;  python3 n3_moving_sun_binaries.py --twin T3 > n3_moving_sun_binaries_TWIN_T3.out

Each exits 0 when its checks pass (main) or when a check fails (twin).

## Sources

- ARA2 action and static results: `closure_2026_12_03/ARA2_bare_law_relativistic_action/ara2_derive.py` (header) and
  `q2_aqual_new.json` (sha256 5ed3b7c15c3d4fa9..., commit 354225bc75).
- ARA3 gates and band: `../FROZEN_CRITERIA.md` (G1 and G2 rows).
- ARA5 DR4 shape: `closure_2026_12_03/ARA5_dr4_shape_test/RESULT.md` and `ara5.json` (commit d7a7e0faa8). Read only.
- Record: AS3 README lines 3, 33, 41, 44; X15 README S0-5 and step 3; CQ2 SEALED_PREDICTION line 15 (V3S-MOVE);
  `astra_goal_2026_11_05/AZ37_moving_sun/README.md`; `research_closure_2026_11_10/DT2_response_audit/moving_clock.md`
  (FB1).
- Flanagan, "Khronometric theories of modified Newtonian dynamics", 2023, arXiv:2302.14846: eqs. 18-25 (slow-motion
  system, continuity eq. 21), Sec. III.2 (eq. 34, order-unity corrections; the foliation is not tied to the cosmic
  frame), Sec. IV (stability, eq. 48), Sec. V (binaries). PROVISIONAL.
- Blanchet & Skordis, "Relativistic Khronon theory in agreement with MOND and large-scale cosmology", 2024,
  arXiv:2404.06584: eq. 17 (tau = t + sigma/c^2), eqs. 27 and 30 (khronon density, velocity -grad sigma, continuity),
  Secs. 3.2.5-3.2.7 (sigma = 0 consistent only for stationary systems; MOND only for stationary systems). PROVISIONAL.
- Blanchet & Marsat 2011, arXiv:1107.5264 and Bonetti & Barausse 2015, arXiv:1502.05554: background only, not re-read
  for this lane.
- CMB dipole speed 369.82 km/s: Planck 2018, from memory, PROVISIONAL. Local-disc velocity dispersions 20-40 km/s: from
  memory, PROVISIONAL; only the conservative floor of 10 km/s is used.
