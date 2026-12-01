# L3K1 RESULT: Neon's round-4 L3-norm khronon, tested

**The algebra is right. The term fails the record's gates.** Neon's equations hold exactly as stated. But the static mu
they produce fails the Saturn bound and Cassini Q2 on both footings, and SPARC on canonical. Its a0(z) proportional to
H(z) fails HZN1's G2 (FRAGILE). The bare term is strongly coupled on FRW. Only alpha1 / alpha2 pass, and that pass is
PROVISIONAL.

The criteria were frozen before any script and committed alone (934f0598a1, sha256 in CRITERIA_SHA256.txt).
AMENDMENTS.md holds A1, A2 (script fixes before any graded number), D1 and D2. The owner said "swing it". TEST lane.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. Cold dark energy is a
gravitating field component, never a particle.

## Words

| question | canonical (a0 9.3603e-11, beta 9.081e-3) | alt (a0 1.1312e-10, beta 1.326e-2) |
|---|---|---|
| Q1 algebra | ALGEBRA HOLDS | ALGEBRA HOLDS |
| Q2 SPARC | **FAILS** (0.0712 > 0.0660) | PASSES THE SPARC LINE [FRAGILE: the algebraic-to-algebraic comparison disagrees] (0.0643 <= 0.0658; +0.0105 over the law algebraic) |
| Q3 a0 proportional to H(z) | FAILS [FRAGILE: MDZ1's brackets span both words] (pull -2.11) | the same |
| Q4a Saturn delta g | **FAILS** (3.76e-14, 5.4 x 7.0e-15) | **FAILS** (4.99e-14, 7.1 x) |
| Q4b Cassini Q2 (AQUAL) | **FAILS** (1.35-1.73 x Hees, all four fields) | **FAILS** (1.68-2.23 x) |
| Q4c alpha1, alpha2 | PASSES (PROVISIONAL) | PASSES (PROVISIONAL) |
| Q5 KiDS (RGK1's chain) | **FAILS**: early MU MISSES (data below), d -7.27; late MU MISSES (data below), d -3.96, FRAGILE (untied B3); both NOT SEPARATED FROM THE LAW | the same |
| Q6 cosmology | BARE TERM FAILS COSMOLOGY | BARE TERM FAILS COSMOLOGY |
| **Overall** | **FAILS AT Q2, Q3, Q4 (a, b), Q5, Q6** | **FAILS AT Q3, Q4 (a, b), Q5, Q6** |

## Q1 algebra (l3k1_sym.py, sympy, exit 0; l3k1_sym.out)

Every claim is confirmed.

- **C8, first.** sqrt(-g) R for the static metric was computed to second order.
  - It equals 2|grad Psi|^2 - 4 grad Phi.grad Psi plus a total derivative.
  - Its Psi equation gives Psi = Phi at linear order.
  - At Psi = Phi it reduces to -2|grad Phi|^2, the Newtonian piece.
  - The khronon's own Psi source is second order. Estimated size at r_M of a 1e11 Msun galaxy: (Psi - Phi)/Phi ~ 1.6e-6
    (canonical) / 1.7e-6 (alt). This is an estimate, not a solve.
- **C1.** The Euler-Lagrange equation in pi of F(lap pi, |grad Phi|) is exactly lap(dF/dtheta), so nabla^2 Pi_theta = 0.
- **C2, C3.** Pi_theta = -beta theta^2 (theta^3 + lambda^3 a^3)^(-1/3), and its cosmic value is -3 beta H/c.
- **C4.** The constraint is w^2 - w - x^3 = 0, with x = lambda a/theta_c = g/a0.
- **C10.** a0 = (3 sqrt(beta)/2) c H. beta is 9.0812e-3 / 1.3263e-2, which is Neon's 9.08e-3 / 1.326e-2.
- **C5.**
  - Varying Phi at fixed pi gives mu = x/(w + x^3)^(1/3), which equals x/w^(2/3) on the constraint (A1).
  - The Routhian R = L - Pi theta at fixed Pi gives the same flux.
  - **The pre-read note is confirmed as a caution, not as an error in Neon's result.** Substituting theta(a) into L and
    varying (the naive envelope) gives a different mu: 0.200 / 1.050 / 1.005 at x = 0.1 / 1 / 10, against the correct
    0.100 / 0.726 / 0.990. Since Pi_theta = -beta theta_c != 0, the Routhian is the correct elimination, and Neon's
    stated mu is the Routhian one.
- **C6.**
  - mu(1) = phi^(-2/3) = 0.725563.
  - High x: mu = 1 - 1/(3 x^(3/2)), so delta g -> a0/(3 sqrt x).
  - Deep x: mu = x - (2/3) x^4, so g = sqrt(a0 g_N).
- **C7.** beta lambda^2 = 4 cancels the a^2 terms. Twin T3 (lambda x 1.1) leaves a residual of -0.42 and a high-x mu of
  1.21, so delta g/g_N -> -0.17. **T3 bites.**
- **C9.** On FRW, sqrt(-g)[R - (beta/2) theta^2] = -6 (1 + 3 beta/4) a adot^2/N + a total derivative, so
  G_cosmo = G/(1 + 3 beta/4). This agrees with BPS eq. 5.32 at lambda' = beta/2.
- **T1, Neon's monomial.** It reduces to s^3 - s^2 = x^3 and mu = x/s, normalised so that mu -> 1.

This mu is sharper than simple-mu: log10(g_L3K1/g_law) is -0.064, -0.107, -0.109, -0.092 and -0.056 dex at g_N/a0 = 0.1,
0.5, 1, 2 and 5. This was computed with l3k1_mu.py and is reported only.

## Q2 SPARC (l3k1_sparc.py; PD1's statistic exactly as HZN2 used it, algebraic)

**Known answer KA1 passes.**
- Law, exact-field: 0.056046 / 0.055826, the same as PD1 L0.
- Law, algebraic: 0.054087 / 0.053718, the same as hzn2_sparc.json.

| | canonical | alt |
|---|---|---|
| L3K1 rms, all / massive | 0.0712 / 0.0670 | 0.0643 / 0.0538 |
| mean residual; M/L median | +0.0104; 0.74 | +0.0045; 0.61 |
| law, algebraic (M/L median) | 0.0541 (0.52) | 0.0537 (0.44) |
| L3K1 minus law, algebraic | +0.0171 | +0.0105 |
| line | 0.0660 | 0.0658 |
| twin T1 monomial (reported) | 0.0688 | 0.0626 |
| twin T2 simple-mu (bites: equals the law, not L3K1) | 0.0541 | 0.0537 |

**POST HOC diagnostic (scratch, not graded).** L3K1 pushes more galaxies onto the M/L grid ceiling of 1.20: 42 of 175 on
canonical (the law: 22), and 32 on alt (the law: 17). The sharper mu gives too little boost near g ~ a0, and the profiled
M/L rises to make up for it. The fail is in the statistic as frozen, not an artefact of the grid; a wider grid would be
a new statistic.

## Q3 a0(z) (l3k1_q3.py)

- KA3 passes: c H(z) gives slope +0.5966 and MUSE pull -2.114, matching HZN1.
- |pull| > 2, so the word is FAILS [FRAGILE: MDZ1's brackets span both words] on both footings.
- The MSA1 pull, -2.73, is reported only.
- Assumption: theta_cosmic = 3H/c on the record's E(z). The G_cosmo change is not refitted.

## Q4 Solar System (l3k1_solar.py; E2's aqual_axi.py imported unchanged)

**(a) Saturn radial delta g.**
- Saturn x is 6.90e5 / 5.71e5. delta g is 3.756e-14 / 4.990e-14 m/s^2, which equals a0/(3 sqrt x) to 4 digits and
  matches Neon's 3.74e-14 / 4.97e-14. That is 5.37 / 7.13 x the 7.0e-15 bound: **FAILS**.
- Reported:
  - Earth 3.92e-15 / 5.21e-15, which is 0.45 / 0.60 of 8.7e-15;
  - Mars 5.97e-15 / 7.94e-15, which is 4.3 / 5.7 x the 1.4e-15 bound.
- **Twins bite.**
  - The monomial T1 gives 3.120e-11 / 3.771e-11, Neon's a0/3 to 1e-3: 831 / 756 x L3K1.
  - Simple-mu gives a0 itself: 1.3e4 / 1.6e4 x the bound.

**(b) Cassini Q2, AQUAL Route A.**
- KA4 passes: E2's canonical E0 value of 2.1997e-26 is reproduced exactly.
- POST HOC spot check (D2): 25-33 iterations to 9e-14, and the finer grid changes Q2 by -0.3 %.

| field | canonical Q2 AQUAL (x Hees 9e-27) | alt | QUMOND, reported (canonical / alt) |
|---|---|---|---|
| E0 | 1.214e-26 (1.35) | 1.514e-26 (1.68) | 9.81e-27 / 1.18e-26 |
| E1 | 1.477e-26 (1.64) | 1.880e-26 (2.09) | 1.34e-26 / 1.67e-26 |
| E2 | 1.517e-26 (1.69) | 1.946e-26 (2.16) | 1.40e-26 / 1.76e-26 |
| E3 | 1.553e-26 (1.73) | 2.007e-26 (2.23) | 1.46e-26 / 1.85e-26 |

- All four fields lie outside the Hees interval on both footings: **FAILS**.
- The sharper mu lowers Q2 against the law's own AQUAL value of 2.44-4.59 x (E2), but not enough to pass.

**(c) alpha1 and alpha2 (PROVISIONAL).**

Source: BPS arXiv:1007.3503. Section 5.4 (eqs. 5.27, 5.30, 5.32, 5.34) was read from the PDF text; appendix E was not
read.

On the screened background, the effective couplings are:
- the transverse coupling alpha_B^T = 2(1 - mu) exactly (identity checked);
- the longitudinal coupling alpha_B^L = -2 alpha_B^T at high x;
- lambda' = (beta/4) F_thth, which goes as beta x^(-1/2).

| | canonical Saturn | canonical 1 AU | alt Saturn | alt 1 AU |
|---|---|---|---|---|
| alpha_B^T / alpha_B^L | 1.16e-9 / -2.33e-9 | 1.32e-12 / -2.64e-12 | 1.55e-9 / -3.09e-9 | 1.76e-12 / -3.51e-12 |
| lambda' | 1.09e-5 | 1.14e-6 | 1.76e-5 | 1.83e-6 |
| alpha1 | +9.3e-9 | +1.1e-11 | +1.2e-8 | +1.4e-11 |
| alpha2 | +1.2e-9 | +1.3e-12 | +1.5e-9 | +1.8e-12 |
| suppression for alpha1, needed / achieved | 1.25e-5 / 1.2e-9 | 1.25e-5 / 1.3e-12 | 1.25e-5 / 1.5e-9 | 1.25e-5 / 1.8e-12 |
| suppression for alpha2, needed / achieved | 5.5e-10 / 2.7e-12 | 5.5e-10 / 3.0e-15 | 8.0e-10 / 5.1e-12 | 8.0e-10 / 5.8e-15 |

- The bounds are 1e-4 and 2.4e-7: **PASSES (PROVISIONAL)**.
- The unscreened baseline (alpha_B = 2, lambda' = beta/2) gives alpha1 = -8 and alpha2 = 439 / 301, outside the formulas'
  small-parameter range.
- The mixed theta-|a| coefficient is reported in the json.
- Caveat: BPS's formulas assume a homogeneous a = 0 background. Using local effective couplings on an a != 0 background
  is this lane's reading.

## Q5 KiDS (l3k1_ko2B.py = RGK1's rgk1_ko2B.py with the mu plant, built by make_l3k1_ko2B.py; l3k1_ko2_grade.py)

**Checks.**
- KA-K5 passes: the LAW plant through the modified machinery gives R 1.0007 against ko2.json's floor of 0.9999 (primary,
  all four cells).
- The run checks pass: 9 / 9 for each plant.
- KA-N passes: 0 of 300 outside, max 2.2e-5 of max.
- KA-B5 reproduces ko2.json's data readings.

**Readings.**
- The L3K1 plant gives R_pred 1.0006 (primary, both types, both footings). It differs from the law's by about 1e-4.
- The early types (0.487 +- 0.071, s_tot 0.087) sit at d -7.27; the late types at d -3.96.
- Both read MU MISSES (data below) and NOT SEPARATED FROM THE LAW.
- In the untied design the late types read MU CONSISTENT (d +0.36), so the late word is FRAGILE.

**Why this fails.** An untruncated mu, with no cut and no cold-component end, carries the law's own-field shape out to
Mpc. The stack cannot tell it from the law, and it fails the stack exactly as the bare law does.

## Q6 cosmology (l3k1_sym.py)

- On FRW about a = 0: F = theta_c^2 + (2/3) lambda^3 |a|^3/theta_c + ..., and the |a|^2 coefficient is exactly 0.
- So alpha_B = 2 at linear order, G_N = G/(1 - alpha_B/2) is infinite, and the linear static Phi kinetic term
  -2 + 2 - 0 vanishes.
- The perturbations are strongly coupled: **BARE TERM FAILS COSMOLOGY**, as Neon said.
- A K(Q) dust sector would fall under KR1's GC-T: a convex K(Q) that meets the forest line captures the dust in every
  galaxy turning around at z_c >= 1.259. Stated, not re-run.

## Reported, not graded: wide binaries (linear AQUAL EFE, E2's K6 form; no DR4 file read or touched)

| | canonical, g_e 1.778e-10 | canonical, 2.078e-10 | alt, 1.778e-10 | alt, 2.078e-10 |
|---|---|---|---|---|
| L3K1 B_par / B_perp | 1.135 / 1.041 | 1.106 / 1.031 | 1.182 / 1.059 | 1.142 / 1.044 |
| simple-mu (form B's law) B_par / B_perp | 1.527 / 1.316 | 1.450 / 1.267 | 1.636 / 1.388 | 1.544 / 1.328 |

The sharper mu cuts the field-dominated boost at 10^4 AU from about 1.3-1.6 to about 1.03-1.18.

## Lean

- L3K1.lean compiles with exit 0 (compile.txt). It proves:
  - the w root and w >= 1;
  - mu^3 = x^3/(x^3 + w), with 0 <= mu^3 < 1 and 1 - mu^3 = w/(x^3 + w);
  - w(1) = phi and mu(1)^3 = 1/phi^2;
  - beta (2/sqrt beta)^2 = 4 and the a^2 cancellation;
  - the FRW coefficient, the alpha_T identity and the monomial normalisation.
- L3K1_MUTATE.lean fails with 5 errors and exit 1 (compile_MUTATE.txt).

## Kept apart (POST HOC)

- The SPARC M/L-ceiling counts.
- The Q2 iteration and grid spot check (AMENDMENTS D2).

Neither changes a word.

## How this could be wrong

1. **Q4c is PROVISIONAL.**
   - Only BPS section 5.4 was read, not appendix E.
   - Local effective couplings on an a != 0 background are a reading.
   - In the PPN expansion the khronon's acceleration is itself first order. A proper PPN derivation on the non-analytic F
     could differ, but not by the 4-5 orders the pass margin holds at Saturn.
2. **The static reduction takes u_i = d_i pi and a_i = d_i Phi to leading order.** The neglected terms are estimated at
   about 1e-6, not computed.
3. **Q2 SPARC uses the algebraic (spherical) relation, as HZN2 did for CEG.** An AQUAL exact-field correction for this mu
   was not built. The law's own exact-field term moves its rms by +0.002, and the canonical fail margin is 0.005.
   - On alt the word sits on the line (0.0643 against 0.0658) and is FRAGILE.
4. **Q4a and Q4b do not depend on SPARC at all.** They fail by 5-7 x and 1.35-2.2 x, on both footings.
   - Saturn's bound is the record's 7.0e-15 (Fienga & Minazzoli 2024, via AX1). A bound looser by 7 x would pass
     canonical (a).
5. **Q3 is FRAGILE by the record's own label.**
6. **Q5 uses the record's untruncated own-field plant.** A cut (rule 6) or a cold end would change it. That would be a
   different theory from the bare term graded here.
