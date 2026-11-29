# CPF1 frozen criteria: a completion of the clock past the fold (2026-11-21)

Frozen before any candidate is written or graded and before any script exists. Never edited after hashing; changes go in
AMENDMENTS.md (POST HOC if written after numbers). Scratch lane, untracked; nothing committed or pushed.
Cold dark energy is a gravitating field component, never a particle. Footings never pooled:
canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2 (the brief's values; a0kit prints 9.354e-11 / 1.1356e-10,
reported beside where a record number used a0kit).

**Disclosure of what was seen before freezing.** I read INVENTORY.md's sources, including COL1 Part 0's M_ph / M_b table
(14.9 M_b inside 100 kpc at log M_b 10.45), CSD1's D_k tables (1-7 %), SLR2a's K1-W2 bound (1.121 / 1.584 M_b), FLD1,
XJ1's shell table at log M_b 10.45 (R_2 = 95.0 kpc at z 0) and CSK1. From these I estimated by hand, before freezing,
that the law's charge inside R_2 is about 14 M_b at log M_b 10.45, about 9 times the K1-W2 bound. I also sketched the three
candidate families of the brief in my head (envelope; count-switched coarse clock; stop at the k-th caustic). The
expectation is therefore not blind; the criteria below are written so that the computed numbers, not the sketch, set
each word.

## 1. Setting (the existing clock; COL1 Part 1 reduction, Newtonian order, spherical, gamma_L = 0)

Clock potential phi, v = grad phi; h = -(phi_t + |grad phi|^2 / 2 + Phi); A = -grad h; K P = a0 A / (a0 + |A|);
clock charge N = mu_K^2 h / K + div P; d_t N + div(N v) = 0; lap Phi = K (rho_b + N), K = 4 pi G.
Free fall: h = 0, A = 0, P = 0. Standing: v = 0 and A = grad Phi (the law). A stream element's caustic count n is the
number of zeros of its Jacobian J along its history (n = 0 before its first crossing). R_k(z, M_b) = XJ1's tabulated
k-th caustic radius (`closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells/`), R_1 = R_fold.

## 2. Requirements a completion must meet (rows)

| row | requirement | how graded |
|---|---|---|
| R0 reduction | where every element has n = 0, the completion's equations are identical to section 1 (term by term) | by construction / symbolic |
| W1 early | off on FRW, at BBN and at the CMB at the record's numbers: no change to H1-H3, H13 (no fold there: n = 0) | follows from R0 if the completion acts only at n >= 1; otherwise a number |
| W1 galaxy | inert in static galaxy wells: any K(Q) dust a completion holds stays under the ceilings mu_K <= 1.00 / 0.765 per Mpc (KiDS) and <= 7.08 / 5.62 (SPARC) (SLR1 W1) | number |
| H rows reached | each of H1-H14 the completion reaches: met with a number or closed form, else "not reached" or "not computed" (stated) | table |
| H12 health | no ghost (kinetic coefficient > 0), no gradient instability (high-k c_s^2 >= 0), at least locally well-posed (hyperbolic principal symbol, or a uniqueness / selection theorem), matter's equation second order. A non-variational completion must in addition not create energy | symbolic + closed form |
| T* target | inside R_k (k = 2 or 3; k declared, not fitted), at z 0 and z 0.3, at the KiDS masses log M_b 9.4, 10.45, 10.7, 10.9: (i) the cold dark energy stands (A = grad Phi on an open set inside R_k), and (ii) its enclosed charge equals the law's, D = N(< R_k) / C_law(R_k) with \|log10 D\| <= 0.10 (CSD1's tolerance); no new fitted constant | numbers |

C_law(r) = M_tot(< r) - M_b with M_tot = g r^2 / G, g the positive root of g^2 = g_N (g + a0) (law S, row 4.2), point
mass M_b. W2 and W3 (SLR1 section 1) are reported, not gated (the brief's target is T*).

## 3. The completion-independent charge bound (computed once, used for every candidate)

Claim to be checked (stated before computing): any completion that (a) keeps the clock's shift symmetry, so that N is
conserved, and (b) obeys R0 outside the multi-stream region, leaves the charge inside R_fold(t) equal to the Lagrangian
charge of the shell at R_fold, which has turned around, so N(< R_k) <= N(< R_fold) <= Q_ta. Q_ta = SLR2a's K1-W2 number
(test-shell infall from z 10 in the footing's FRW background, M_b ramped over 1 Gyr, or switched on at once; self-gravity
bracket 1.727 from SLR2a A1). The bound line: T*(ii) is unreachable for every completion in this class where
Q_ta / C_law(R_k) < 10^-0.10 = 0.794. Computed per footing, per KiDS mass, k = 2, 3, z 0 and 0.3 (all table masses
reported). Reported beside it, no label: the fair-share ceiling of the self-gravitating (CMB-cold) regime,
F_b,max = 5.41 / (C_law(R_k) / M_b), the retained baryon fraction a fair-share delivery would need.

## 4. Candidates

At most three NEW completions, each written as equations, each with: its reduction before the fold, what it gives for
the stream count k, whether the standing layout is the law's, and a screen table over the rows of section 2. A
candidate is SAME AS an inventory item if, on the region where it acts, its equations are identical to that item's
(identity shown, not asserted); the item's record verdict then carries, and T* is still reported.

## 5. Words

Per candidate (first applicable, in this order):
- **SAME AS <inventory item>**: identity shown.
- **FAILS AT <row>**: the first failing row in the order R0, H12, W1, T*, other H rows (all failing rows listed).
- **PARTIAL (<rows met>)**: R0 and H12 met, T* not met; lists the rows met (e.g. PARTIAL (R0, W1, H12)).
- **CANDIDATE SURVIVES THE SCREEN**: R0, W1, H12 and T* met on both footings, every reached H row met.

Lane word:
- **NOT CONSTRUCTIBLE (<obstruction>)** if the section 3 bound fails at every KiDS mass, both footings, k = 2 and 3,
  z 0 and 0.3, and no candidate survives; the obstruction is then named with its numbers and the exits it leaves
  (which section-4-of-SLR1 keys or new physics a completion would need).
- Otherwise the candidate words stand alone.

H12 screenability for CSK1's crossing rule: stated YES under a candidate if that candidate gives the count n a field
equation and its principal symbol can be graded; the grade itself is then reported.

## 6. Known answers (all must pass, else the lane words read NO VERDICT)

- **KA1 (row 9.3 of EQUATIONS_IN_ORDER):** J = 1 - A sin(Omega tau) solves J'' = Omega^2 (1 - J), J(0) = 1 (sympy residual
  0); min over tau >= 0 of J is 1 - A for A > 0, so J reaches 0 iff A >= 1; with A = 1/(Omega tau_f), iff
  Omega tau_f <= 1. Numeric scan A in {0.5, 0.999, 1.0, 1.5}: folds exactly for {1.0, 1.5}.
- **KA2 (SLR2a K1-W2):** independent integrator reproduces Q_ta / M_b = 1.1208 (1 Gyr ramp) and 1.5835 (at once),
  canonical setting (KD1 kd1.json), relative line 2e-3.
- **KA3 (CSK1 KA5 / XJ1):** R_2 / R_fold in [0.680, 0.684] and R_3 / R_fold in [0.533, 0.538] at z 0, every table mass
  log M_b 9.4-12, both footings.
- **KA4 (COL1 Part 0):** C_law / M_b at 10 / 30 / 100 / 300 kpc, log M_b 10.45, canonical: 1.12 / 4.16 / 14.9 / 45.8
  (relative line 3 %; COL1 softened the mass over 1 kpc and may have used a0kit's a0).
- **KA5 (Lax-Oleinik / adhesion, textbook):** 1D free streaming v0(q) = -sin q (phi0 = cos q), t = 2: at x = +0.3 there
  are three streams; the minimum-phi stream (maximum proper time) is the one not yet crossed (its q has the same sign as
  x), and the selected velocity jumps at x = 0 with u(0-) > u(0+) (converging).

## 7. MUTATE twin (`--mutate`; must bite, else NO VERDICT)

- **M1:** law off in C_law (g = g_N, so C_law = 0): the section 3 bound must flip from blocking to not blocking at every
  graded cell.
- **M2:** KA5 with the maximum-phi selection: the selected stream at x = +0.3 must be the crossed one and the jump must be
  diverging (u(0-) < u(0+)).
- **M3:** M_b = 0 in KA2's integrator: Q_ta = 0.

## 8. Compute and limits

Light: one Python script (`python3 -I -B`, nice 19, one thread), sympy for KA1 and health; expected well under a minute.
Spherical, point-mass baryons; the R_k are XJ1's (law-dominated limit, FLD1 device). Nothing downloaded. No existing
file edited. JNC1's folder is not touched.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
