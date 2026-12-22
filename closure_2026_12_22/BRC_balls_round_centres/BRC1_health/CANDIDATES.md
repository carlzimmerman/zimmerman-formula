# BRC1 CANDIDATES (committed alone, before any script of this lane)

Spec: `../FROZEN_CRITERIA.md`, row BRC1. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; five numbers by hand (power 1/2, blur s = r^2/3, X = 100 and 1, sigma = 0.05, cut L). None is re-tuned.
Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. **Not blind:** the quick look, SYN20, PKW4 and BRC5's plan were read. No number of this lane exists yet; sections 1, 2 and 5 are pen and paper.

## 1. Equations

One term: T = Sum_p Int_{r>L} dr D V. xi = x - p, G_s(xi) = (2 pi s)^(-3/2) exp(-xi^2/2s), A = -s Hess rho_s/rho_s at the peak, f = rho_s/(rho_s + X rho_mean), D = (det A)^q f^(3q), q = 1/2.

**T1.** V1 = Int_0^Mb [H - GC/r^2]_+ dm. With m1 the ordinary mass at which H(m1, r) = GC/r^2: dV1/dMb = [H(Mb) - GC/r^2]_+, dV1/dC = -(G/r^2)(Mb - m1).
**T2.** V2 = Int_0^M [H2 - Gm/r^2]_+ dm; dV2/dM = [H2(M) - GM/r^2]_+.

Added potential on ordinary matter from T1 (minus the slope of T in the mass at x), three parts:

    phi_b(x) = - Sum_p Int dr { D dV1/dMb  step(r - |xi|)                                                     (ball)
                              + V1 D q (G_s/rho_s) [ tr A^-1 - xi.A^-1.xi/s - 3 + 3(1 - f) ]                  (centre factor)
                              + (G_s/rho_s) (A^-1 xi) . J }                                                   (the peak moves)
    J = d(D V1)/dp at fixed matter = V1 D q tr(A^-1 dA/dp) + D ( dV1/dMb dMb/dp + dV1/dC dC/dp ),   dA_ij/dp_k = -s d_ijk rho_s/rho_s,   dMb/dp = Int_ball grad rho_b.

Cold matter feels T1 only through C: phi_c(x) = + Sum_p Int dr D (G/r^2)(Mb - m1) step(r - |xi|): a push away from the peak of strength D G (Mb - m1)/r^2. T2: the same three parts with all matter in place of
both; everything feels it alike. **The move of the peak** gives nearly the same push to everything inside the blur, and it carries the reaction: what the cold matter in a ball gives back lands on the ordinary matter that holds the peak.

**Lone point.** A = 1, J = 0. For H = y^a (a0 = G = 1, y = m/r^2) the pull is P(a) y^a, P(a) = 1 + q sqrt(6) (2/3)^a Gamma(a + 1/2)(1/2 - a)/(1 + a). P(1/2) = 1, so H = the law's extra at low pulls; P(0) = 2.085, so H = 0.48 a0 at high pulls.
H follows from one Mellin integral. T2 asks for zero pull above N = a0 sigma/(1 - sigma) = 0.053 a0, but the wide balls still pull there and a bracket cannot be negative: the law cannot come back exactly. Hand size: up to 5 per cent of Newton near that radius.
Both terms together round a bare ordinary body: (1 + sqrt(sigma)) = 1.22 times the law's extra pull far out.

**Two bodies at low pulls.** V = (2/3) sqrt(G a0) m^1.5/r, so T scales: T(d) = T(1) - (2/3) sqrt(G a0) [(M+m)^1.5 - M^1.5 - m^1.5] ln d. The pull is right at **every** distance, through the merger too, as long as the bodies are points, X rho_mean is out of reach and L is small.
For T2 the same with sigma a0.

**Merging peaks.** Fold: D goes as (r* - r)^(1/4), its slope as (r* - r)^(-3/4), the moving peak's part as the same power. All integrable in r, and Int (r* - r)^(1/4) dr is smooth in r*. So a plain merger gives a finite, smooth force. Trouble needs more:
- (i) an exactly balanced pair: with h the imbalance, T has a term |h| (scaling mu ~ h^(2/3), D ~ h^(1/3)): the pull on third bodies **steps** when h changes sign;
- (ii) a peak that lives only between two blur sizes and is just being born, or two such stretches that join: T goes as e^(3/4), the force as e^(-1/4): infinite for an instant, no kick;
- (iii) even directions: with n of them D goes as e^(n/2) for ripples e. Sheet: T ~ |e|. Thread or ring of equal maxima: T ~ |e|^(1/2), force infinite. Even medium: |e|^(3/2) if Mb is counted in full, |e|^3 if Mb too is counted less the mean (BRC5's reading; the frozen text says C and M). Newton's part is e^2, so these
  states have no ordinary small ripple and more than one future.

**Off centre in the halo** (small offset, both rigid, halo density rho_c falling outward):

    pull back / Newton's = Int dr (-rho_c') [Mb - D (Mb - m1)] / Int dr (-rho_c') Mb.

Never negative if 0 <= D <= 1. Exactly zero where D = 1 and the law wins at every radius: then cold matter feels no pull from the galaxy, so the galaxy feels none from the halo.
**Cold matter round one galaxy:** net pull G(C + Mb - D(Mb - m1))/r^2 >= GC/r^2: never outward. **Between two galaxies** both balls count the same mass: hand, on the midplane near 0.8 d, push 1.4 times the pull. Net outward, in a shell.
**Floor.** T1 + T2 at fixed mass grow only as the log of r_max/L if the count of overlapping balls, weighted by D, is bounded. Then E = K + U bounds K: no runaway.

## 2. Rows, lines, class (A decides FAILS, B decides EXCEPT)

| row | asks | line | class |
|---|---|---|---|
| R1a | T1: law round a lone point, g_N/a0 1e-4 to 1e4; H > 0 and rising | 1e-3 of the total pull | A |
| R1b | T2: the same, down to 1e-5 | 5 per cent of the total pull | B |
| R2a | the variation above = slope of the energy by differences, lumpy lopsided matter (8 ordinary, 8 cold lumps, both terms, rho_mean on) | 1e-4 of the rms force | A |
| R2b | sum of forces, sum of torques | 1e-6 of the sum of sizes | A |
| R2c | energy in motion through mergers of peaks | drift under 1e-3 of the largest kinetic energy, and falling with the step | A |
| R3 | pull between two bodies at low pulls, m/M 1, 0.1, 0.01, T1 and T2 | 2 per cent | A |
| R4a | equal pair and 10 to 1 pair through the merger, galaxy sizes, with and without halos: force on the bodies finite at every distance; its impulse over a window goes to zero with the window | yes / no, by numbers with exponents | A |
| R4b | places (i), (ii): powers measured. Integrable (above -1) | integrable, else kick | A |
| R4c | no infinite force and no step for third bodies in (i), (ii) | yes / no | B |
| R5a | galaxy off centre in its own counted halo, 1e8 to 1e11 Msun, offsets to 0.3 R200: pulled back everywhere | > 0 | A |
| R5b | the same, strength | at least 0.2 of Newton's | B |
| R5c | floor of the energy; the weighted count of overlapping balls in lattices, sheets, random and clustered points, and a search | finite, not growing with the number of bodies | A |
| R5d | cold matter near one galaxy: never pushed outward | exact | A |
| R5e | the same near two or more galaxies | none, else size and place | B |
| R6a | discs: speed needed over the plain algebraic law's, small ripples; PKW4's three discs and its line | at most 1.25 | A |
| R6b | the same discs with their real random speeds (PKW4's D3) and their own outward slope: ripples in both directions, crests up to 30 per cent, 0.3 to 10 kpc, do not grow | grows = fails | A |
| R6c | (iii): even sheet, thread, medium: extra energy at least second order in the ripples | yes / no; the size in the early universe (z 1000 to 0) printed against 2 per cent | B |

**Word per footing:** FAILS AT (rows) if any A row is missed; else HEALTHY EXCEPT (rows) if any B row is missed; else HEALTHY. A row that a program cannot settle is named as open and never counted as held.

## 3. Method

Matter = Gaussian lumps: blurred density, its slopes and the mass in a sharp ball are closed forms, no mesh. Peaks by climbing from every lump and from the peaks at the next blur size, then Newton steps.
Each peak is followed in r; where it dies the end is found by bisection and the root is integrated with a fourth-power change of variable. Halos: BLW6's counted halo (`blw6_lib.py`, read only).
Second route: the lone body and the off-centre formula by one-dimensional sums, against the lumps.
MUTATE: H without the centre factor's own push (H = the bare law) must break R1a, exit 1. MUTATE2: the move of the peak left out must break R2a and R2b, exit 1.
Lean: stronger wins; the net pull on cold matter; the off-centre sign and its exact zero; balance of forces from invariance; Int of the root and its smooth slope; impulse of the -1/4 power; a sheet with a first-order gain is never at rest; K bounded. A twin of altered statements that must fail.

## 4. Tried and not tried

Both terms, separately and together; both readings of Mb where it matters. The "larger of the two pulls" row is not an energy as written, so it has no health; that is said, not scored. No relativity. No mesh runs.

## 5. Hand estimates and odds (disclosed)

- A flat sheet at the Sun's column, ripples of height e in both directions at 1 kpc: extra force over Newton's about 0.85/e: 8 times at 10 per cent. The disc's own slope hides crests under about 6 per cent at 1 kpc. So **R6b is the danger**: stars at 35 km/s hold 1 kpc, but perhaps not 2 kpc.
- Off centre: 0.4 to 0.8 of Newton's. R6a: ratio at or under 1, because a small ripple makes no peak.
- Early universe: T1 over Newton about 2e-3/sqrt(e) at z 10, 1e-4 at z 1000: small only because X = 100.
- Expected missed: R4c 0.85, R5e 0.85, R6c 0.95, R6b 0.45, R5b 0.1, any other A row 0.1.
- HEALTHY 0.02; HEALTHY EXCEPT 0.48; FAILS AT 0.50.

Termination line: BRC1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
