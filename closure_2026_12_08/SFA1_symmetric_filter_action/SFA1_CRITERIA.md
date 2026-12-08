# SFA1: a symmetric filter action for the law (frozen criteria)

Frozen 2026-12-08 12:26 UTC, committed alone, before any script or number of the lane.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Changes no gate word. Adopts nothing.

**Not blind.** The lane's author knows TSS1 and its addendum 1, SGS1 and its addendum A1, TWS1, TWR1, ARA6, HHG1,
GQS1 and its addendum, GMA1, HSK1, the 2026-09-04 coherence-length note (`hunt_2026/f29_coherence_length_law.py`),
KT14 to KT20, CZ2 to CZ5, AX1 and P4R1. By-hand estimates made before this file are in section 8.

## 1. Why this lane

Carl's words, 2026-12-08: "find the healthy action". The record's soft tidal screen meets every data line as a
template, and its three carriers are blocked (C5: GHOST beside a NOT EVALUABLE word; generalised QUMOND: unstable in
coherent cold gas sheets; the field-value key: healthy, 16 to 18 AU). All three multiply the law's energy by a screen
function S of a key. A falling S is convex somewhere, and that is what KT40's obstruction and GMA1's sign both use.

The record also holds a screen with no S: the law read on a low-pass-filtered Newtonian potential with one fixed
length (2026-09-04 note; KT14 to KT17 with the length tied to r_M). AX1 (2026-11-04) set it aside because the
once-filtered form "has no action". ARA6 graded a fixed length only in v3s's interior ("hedgehog") shape, which
fails Mars by about 1e4 at the length DR4 wants.

This lane writes the filtered law so that it does come from an action, and grades it.

## 2. The action (non-relativistic)

Fields Phi (the potential matter feels), phi (auxiliary), psi = K phi. K is a linear, self-adjoint, isotropic
low-pass filter with Fourier symbol 0 < K^(k) <= 1, K^(0) = 1, and one length ell.

    L = rho (v^2/2 - Phi) - (1 / 8 pi G) [ 2 grad Phi . grad phi - |grad phi|^2 - a0^2 Q(|grad psi|^2 / a0^2) ],
    Q'(z) = nu(sqrt z) - 1,   nu(y) = 1/2 + sqrt(1/4 + 1/y)   (the record's law, read from cw1.py)

Varying Phi: laplacian phi = 4 pi G rho. Varying phi: laplacian Phi = laplacian phi + K div[(nu - 1) grad psi].
So Phi = phi_N + K Phi_ph[K phi_N]: the filter acts once on the source side and once on the response side. With
K = 1 this is the record's QUMOND ("PQ") form. No screen function and no second-derivative key appear.

**Two declared members:**
- **Y1 (primary):** K^ = 1 / (1 + k^2 ell^2). Local: (1 - ell^2 laplacian) psi = phi imposed by a multiplier
  field; every equation is second-order elliptic.
- **GA (secondary):** K^ = exp(-k^2 ell^2 / 2). Total kernel K^2 is a Gaussian of width sqrt(2) ell.

ell is one free constant, FITTED. The kernel shape is CHOSEN (two members declared here, no other graded).

## 3. What is computed

For a point mass M in a uniform external Newtonian field, with CW1's solver exec'd from its pinned source exactly
as TWR1 / TSS1 do (external field 1.9e-10 m/s^2 for binaries, 2.32e-10 for the Sun; the law's nu; L = 64,
nmu = 96, 200 nodes per decade):

1. **Inner filter.** The point mass's Newtonian field is replaced by that of the K-smoothed mass, enclosed fraction
   m_K(r / ell): GA erf(t/sqrt2) - sqrt(2/pi) t exp(-t^2/2) (CW1's own `fsm`); Y1 1 - exp(-t)(1 + t). The solver's
   nonlinear multipoles a_l, b_l and potential Phi_l follow, with xi = ell / r_M as its width.
2. **Outer filter, l = 0.** The phantom mass profile m_ph(x) = -x^2 a_0(x) is convolved with K shell by shell,
   with the closed forms for the mass of a K-smoothed thin shell of radius a inside r:
   GA (1/2)[erf((r-a)/(sqrt2 ell)) + erf((r+a)/(sqrt2 ell))] - (ell / (a sqrt(2 pi)))[e^{-(r-a)^2/2ell^2} - e^{-(r+a)^2/2ell^2}];
   Y1 r <= a: (1/2a)[(r - ell) e^{-(a-r)/ell} + (r + ell) e^{-(a+r)/ell}], r >= a: 1 - ((r + ell)/2a)[e^{-(r-a)/ell} - e^{-(r+a)/ell}].
   gamma_avg(r) - 1 is the filtered phantom mass inside r over M.
3. **Outer filter, l = 2 at the centre.** C2 = (4 pi / 15) integral r^2 [K''(r) - K'(r)/r] Phi_2(r) dr:
   GA (4 pi / 15 ell^4) integral r^4 K Phi_2 dr; Y1 (1 / 15 ell^2) integral e^{-r/ell} (r/ell^2 + 3/ell + 3/r) Phi_2 dr.
   Q2 = 3 |C2| a0 / r_M (the record's convention, cw1.py).
4. **Planets.** Extra radial acceleration a0 (4 pi / 3) x_p n_c, n_c = integral K(a) dm_ph(a) (the filtered phantom
   density at the centre; the next term is of relative order r_p / ell, under 1e-3, left out).
5. **Pairs.** The record's convention is kept: a pair is one body of total mass M_t at x = r3d / r_M(M_t), with
   xi = ell / r_M(M_t) per pair, read from a table over xi (41 log nodes, 0.1 to 10) and x.

**ell grid:** 10^(k/16) kAU, k = 8 to 24 (3.16 to 31.6 kAU, 17 points), the same for both members and footings.

## 4. Rows and lines (all from the record, unchanged)

- **R1 bins:** DR4's seven bins through ARA6's `sepbins` and `chi2` (TSS1's slices); line chi2 <= 14.067 (p >= 0.05).
- **R2 Cassini:** Q2 <= Park's 5.2e-27 s^-2 (gate G1's letter). Hees's 9.0e-27 is printed beside it.
- **R3 planets:** Earth, Mars, Saturn against TWR1's PLAN (8.6e-15, 1.40e-15, 6.9e-15 m/s^2); line worst <= 1.
- **R4 band:** the pooled estimator (TWR1's pipeline, `fit`, `vt_custom`, TSS1's seeds) inside Arm A's band,
  1.1614 to 1.1814 canonical and 1.1917 to 1.2267 alt, on the four saved populations (S4) AND on the sixteen
  extended ones (EXT, TSS1's draw seed 20261209).
- **R5 SPARC (gate G10a), analytic, not re-run:** the filter changes a smooth field of scale R by at most
  2 (ell / R)^2. Row: that bound at SGS1's smallest innermost radius (80 pc) for the largest grid ell, line 1e-4.

## 5. Health rows (non-relativistic)

- **H1 convexity:** nu - 1 > 0 and d[y (nu - 1)]/dy > 0 on y from 1e-6 to 1e6 (2,401 log points). These are the two
  eigenvalues of the law's response matrix M, so the energy is convex in grad psi.
- **H2 filter:** 0 < K^ <= 1 on k ell from 1e-4 to 1e4 for both members.
- **H3 no contact term, bounded growth:** for a uniform medium the dispersion is
  omega^2 = c_s^2 k^2 - 4 pi G rho0 [1 + K^(k)^2 m], m between the eigenvalues of M. Rows: (a) the contact speed
  c*^2 = lim k->inf (c_s^2 k^2 - omega^2) / k^2 is zero (GQS1: 0.26 to 0.34 km/s); (b) growth^2 <= 4 pi G rho0 nu at
  every k, on y in {0.1, 1, 1.36, 1.77, 10} and k ell in 1e-3 to 1e3; (c) GQS1's medium M1 as its criteria define
  it (10 K, mu 2.33) at n_H2 1e4 cm^-3 and at GQS1's own rho0 = T*/(4 pi G) for T* 4.22e-26: growth rate over
  the Newtonian Jeans rate at k ell = 0.1, 1, 10, 100, and whether any k with c_s^2 k^2 > 4 pi G rho0 nu grows.
- **H4 degrees of freedom:** in the local form (Y1) the fields Phi, phi, psi and the multiplier carry no time
  derivative; the velocity Hessian of the field sector is identically zero (sympy). Zero propagating modes added.

**Health word:** HEALTHY (NON-RELATIVISTIC) iff H1, H2, H3 (a, b, and no growth above the law's own Jeans line in
c) and H4 hold; otherwise NOT HEALTHY: <row>.

## 6. Controls (stage 1, committed before any graded number)

- **K0 pins:** sha256 of ara6.py, twr1.py, twr1.json, cw1.py, cq1.json, wide_binary_pipeline.py, wb_score_dr4.out
  equal TSS1's pins.
- **K1 no filter:** at xi = 1e-4 the table equals the unfiltered gamma_PQ,avg to 1e-4 on x in 0.05 to 100, both
  members; the bins give the bare law's 48.83 / 84.54 to 0.05; the zero template gives 27.67 to 0.01; the pooled
  estimator at K = 1 gives TWR1's 1.146875 / 1.206875 to 1e-4.
- **K2 linear asymptote:** the unfiltered solver's gamma_avg - 1 at x = 1e3 equals nu_e - 1 + lambda/3,
  lambda = y nu'(y) at the external field, to 1e-3 relative.
- **K3 outer filter:** (a) a point phantom mass gives m_K(r/ell) to 1e-9; (b) Phi_2 = C x^2 returns C to 1e-6;
  (c) phantom mass is conserved, filtered = unfiltered at x = 1e4, to 1e-6 relative, at every table node.
- **K4 end to end, linear regime:** at eta = 50, xi = 1, the pipeline's centre density n_c and Q2 equal the linear
  formulas c_iso n_K2(0) and (8 pi / 15) |lambda| n_K2(0) (units of M / r_M^3 and a0 / r_M), n_K2(0) the total
  kernel's central value (GA (4 pi ell^2)^-3/2, Y1 1 / (8 pi ell^3)), to 2 %.
- **K5 convergence:** halving the nodes per decade and L changes gamma - 1 by <= 1e-3 relative on x in 0.3 to 30
  and Q2, n_c by <= 1 %, at xi in {0.3, 1, 3}, both footings and members.
- **K6 table:** interpolated against direct at three off-grid xi: <= 1e-3 absolute in gamma - 1.
- **MUTATE (cusp):** the outer filter dropped for Y1 (a single Yukawa in all, the hedgehog shape) at ell = 0.09 pc
  must exceed the Mars line by more than 100, and the unmutated Y1 at the same ell must sit under 1.
- **KR:** one thread, niceness >= 15, peak RSS under 3 GB.

A failed control: the lane word is NOT EVALUABLE; a reading may be given beside it only under a departure committed
alone.

## 7. Words

Per member and footing, over the ell grid:
- **MEETS EVERY LINE:** some grid ell holds R1, R2 (Park), R3 and R4 on S4 and on EXT together.
- **MEETS EVERY LINE BUT PARK:** the same with Hees in place of Park, and no ell meets Park's.
- **NO WINDOW: <rows>:** otherwise, with the rows that never hold together and the nearest miss.
- **ONE ELL ON BOTH FOOTINGS** is added when a common grid ell earns the same word on both.

Lane word, per member: the health word, then the footing words. The primary member (Y1) heads the result; GA is
reported beside it at equal length. Stage 2 runs once. A finer ell grid, another kernel, or the S' analogue are
addenda with their own frozen criteria.

## 8. By-hand estimates made before this file (not results)

Linear response at the external field: gamma_avg - 1 = c_iso times the total kernel's enclosed fraction,
c_iso = nu_e - 1 + lambda/3, about 0.30 / 0.37 at the Sun's field and 0.37 / 0.45 at the binaries'. A cusp-free
kernel gives a linear force near the Sun; Saturn's line binds and puts the total Gaussian width at about
8.7 / 9.3 kAU or more (GA ell about 6.2 / 6.6 kAU), Y1 ell at about 7.4 / 7.9 kAU or more. Cassini there is about
0.2 to 0.4 of Park's line. A Gaussian of total width near 12 kAU looks like the n = 1 tidal template at 10 and
20 kAU. **Guess:** GA has a thin window near ell 8 to 9 kAU; Y1 is at the planets' edge and may have none; health
rows hold by construction. Not computed: bins, band.

## 9. Limits, stated now

- Non-relativistic only. The relativistic completion is NOT graded here. Remark (an argument, not a row): with the
  filter built on the preferred frame's spatial Laplacian, the kinetic form is K H K, congruent to the unscreened
  one, so its signature is that of the unscreened theory.
- The pair convention of step 5 is the record's, not re-derived for the filter.
- Outer globular clusters are far larger than ell and see the unscreened law (P4R1: Pal 4's rejection NOT ROBUST).
- DR4's bins fit a flat offset as well as a screen; the excess may be contamination.
- Only G2's rows, the Sun's rows and the SPARC bound are graded. Every other gate works at scales far above ell
  and is unchanged by construction; none is re-graded.
- ell is fitted and the kernel chosen. No gate word changes; G2 stays FAILS for form B as adopted. Replacing
  form B's screen is Carl's decision.
