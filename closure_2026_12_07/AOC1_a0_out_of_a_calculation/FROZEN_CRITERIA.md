# AOC1 frozen criteria: an ingredient that makes a0 come out of a calculation

Frozen and committed ALONE before any candidate number is computed. Record check: `RECORD_CHECK.md` (aa1a17bc54).

**Not blind.** The coordinating brief carried hand results for T1 (continuation j(s): root only for beta > 3 with h < 1;
Re j(i s): no in-band root; j(-s): s = 0.573 at beta = 1, kappa 5.05, h = 5.789 only at beta = 3/(32 pi)) and hand
estimates for T3 (N ~ 1e-2 against 32 pi) and T4 (far too small). My own hand expectations before freezing: every T1
member gives h of order 1 or below (kappa 3 to 30) and fails the quasi-static check Q below; T2 TUNED; T3, T4 DUPLICATE
of `kappa_closure/k02` at 1e-5 or below; T5 no stationary point on the default sign; T6 TUNED by L*; T7 EXCLUDED; T8
EXCLUDED. These are stated so that a reader can see what the numbers were expected to be.

## 0. Conventions

- c = 1 inside the algebra, K = 4 pi G. h = c H_Lambda / a0, H_Lambda the de Sitter (asymptotic, matter-free) rate.
- Any output h is turned into kappa on each footing, never pooled:
  - canonical: kappa_can = sqrt(8 pi / 3) / h (density rho_Lambda; the record's kappa = 1/2 is h = sqrt(32 pi / 3) = 5.7888);
  - alt: kappa_alt = sqrt(8 pi Omega_Lambda / 3) / h (density rho_crit, record cosmology H0 = 67.4, Omega_Lambda = 0.685).
  - Also printed: the predicted a0 = c H_Lambda / h in m/s^2 against each footing's a0 (9.360324825027975e-11 /
    1.1312035414413022e-10).
- BAND: [0.227, 0.607] (CFG493 0.417 +- 0.095 at 2 sigma), applied to each footing's own kappa, as in KAP32.
  For an in-band output also print the distance to 0.500 and to 0.417, 0.450, 0.580 (canonical) / 0.4825 (alt).
- An output that does not exist (no positive root, or a root only at h = 0 or infinity) is NO EQUATION.

## 1. Words per candidate (frozen)

- **OUTPUT IN BAND, NO TUNED NUMBER**: kappa in the band from the default choices stated below (both footings printed).
- **DECOY**: a definite number outside the band (given).
- **TUNED**: a free number or free function sets the answer (named, with the value it would need for 1/2).
- **NO EQUATION**: the ingredient gives no equation for a0 (or the equation has no admissible root).
- **DUPLICATE**: the record lane that already did it (named); a refreshed number may be printed as information.
- **EXCLUDED**: keeps Planck's constant, or needs a particle, or breaks the static law.
- Menu rule (for a candidate whose defaults are a frozen menu, T1): the word is DECOY if every menu member with an
  admissible root lands outside the band; TUNED if members land both inside and outside; OUTPUT IN BAND only if every
  member with a root lands inside.

Lane word: **FOUND** (at least one OUTPUT IN BAND that also passes all health checks H1-H4) / **NONE** /
**ONE CANDIDATE NEEDS A HEAVIER LANE** (with the exact calculation).

## 2. Health checks (for any candidate that produces a number)

- **H1 static law exact**: on a static space-time the field equation is the record's law, mu(u) = u/(1+u), exactly.
- **H2 quasi-static law in the expanding universe**: for a galaxy embedded in today's background with the khronon's
  slices carrying the background extrinsic curvature K_mn = H0 h_mn (frozen default: the khronon's foliation is the
  cosmic one through bound structures), the law's argument must not move by more than 1 % of A^2 at
  g_N = 0.01 a0. Operationally for T1: s0 = sqrt(|beta|) H0 / a0 must satisfy s0 <= 0.01, with H0 = H_Lambda /
  sqrt(Omega_Lambda) from the candidate's own h. (Alternative, NOT the default: slices inside bound structures have
  K_mn = 0; noted, not graded.)
- **H3 early universe**: at H between 10 H_Lambda and 1e6 H_Lambda the Friedmann equation is defined (real) and the
  added term is within 10 % of 3 H^2.
- **H4 a0(z) and stability**: a0's time behaviour stated; the de Sitter point is an attractor (dE/dH > 0 at the root,
  E(H) the left side of the first Friedmann equation minus 8 pi G rho), and the coefficient of (delta A)^2 about the
  background has the static sign (J'(y0) > 0; a flip is a ghost-sign change of the clock's A-term).
- No extra tuned number (if one is needed, the word is TUNED).

## 3. The candidates with every default choice

**T1 TWO-BRANCH FUNCTION.** Replace u^2 = A^2/a0^2 in the law's term by y = Y/a0^2, Y = A^2 - beta1 K_mn K^mn -
beta2 K^2 (K_mn the slices' extrinsic curvature, K its trace); the sector is (a0^2/K) J(y) with J(y) = j(sqrt y) for
y >= 0; drop the separate Lambda. Minisuperspace (flat FRW, unitary gauge, lapse N): derive the first Friedmann equation
by varying N, independently in sympy. On FRW Y = -beta H^2, beta = 3 beta1 + 9 beta2.
- Menu of (beta1, beta2), frozen: (1, 0), (0, 1), (1/3, 0), (0, 1/3), (1, -1), (1, -1/3), each with both overall signs:
  beta in {+3, -3, +9, -9, +1, -1, +3, -3, -6, +6, 0, 0}. beta = 0 is NO EQUATION.
- beta < 0: y > 0 on the background, J needs no continuation (member A').
- beta > 0: y < 0, continuations frozen (phi(s) = J(-s^2), s = sqrt(beta) H/a0):
  A: j(s) (even in sqrt|Y|); B: -j(s) (odd); C: j(-s) = -s - ln(1 - s) (other branch of sqrt); D: -j(-s);
  E: Re j(i s) = -(1/2) ln(1 + s^2) (the continuation of J's analytic part, J'(y) = 1/(2(1 - y)) on that part).
- De Sitter point (rho = 0): root of the derived equation; second route: solve the minisuperspace constraint directly in
  H with numerical derivatives of J.
- For each member: kappa (both footings), H2 (s0), H3, H4 (attractor sign, J'(y0) sign). Also print the beta each
  continuation would need for h = 5.7888 (the TUNED value).

**T2 DYNAMICAL a0.** a0 and b become functions of a dark-energy field phi with potential V(phi) = rho_DE(phi):
a0(phi) = kappa sqrt(G V(phi)). Default: minimally coupled canonical phi. Question: does any background or attractor
condition fix kappa? Computed: the phi equation on FRW (does the law's sector source it there?) and the order of the
source from structure. Kill: if kappa remains a coupling constant of the action, TUNED (kappa = 1/2 needed).

**T3 GLOBAL VARIATION.** a0 is a global (space-time constant) variable varied in the action, Lambda = N a0^2 with N a
pure number. The a0-variation gives the constraint N = < 2 j(u) - u j'(u) > (space-time average). kappa_can = sqrt(8 pi / N).
Defaults: the present-epoch volume average with (i) k02's record peculiar-acceleration field (Maxwellian, sigma_g0 =
0.0062 and 0.0125 a0 canonical; 0.0052 and 0.0104 a0 alt) and (ii) a generous bound-structure term: all of
Omega_m = 0.315 in isolated point masses M in 1e8 to 1e15 Msun, each in its Wigner-Seitz sphere, field from the law
with no cancellation (an over-estimate). The b-dependence of F is set to zero on the background (Pi = 0). Expected word
DUPLICATE (k02); the number is information.

**T4 BACKREACTION.** rho_DE = space-time average of the law sector's energy density over structure. Default bound:
X = max(<j>, <u j' - j>, <u j'>) with the same two field models as T3; kappa_can = sqrt(4 pi / X). Expected DUPLICATE (k02 G2).

**T5 EUCLIDEAN STATIONARITY (own).** Lambda is selected by stationarity of the on-shell Euclidean action with respect to
Lambda. Default: Euclidean de Sitter S^4 of radius l = 1/H, the khronon on the static-patch foliation (the only
foliation where the law's sector is on), sector sign from S_E = -S_L for static fields:
S_E(l) = -pi l^2 / G - (a0^2/K) 8 pi^2 l^4 G2(h), G2(h) = int_0^1 x^2 j(h x / sqrt(1 - x^2)) dx. Stationarity:
h^2 + 4 G2(h) - h G2'(h) = 0. Information only: the opposite sign, h^2 = 4 G2 - h G2'. Known weakness, stated before the
number: KDL1 C3 found the static clock is not a regular solution for a0 > 0 (a test field), so any number here fails
H4-type consistency and cannot make the lane FOUND.

**T6 STIFFNESS-SCALE GLOBAL VARIATION (own).** Identify the stiffness scale with the vacuum, b = Lambda / (8 pi G), and
vary Lambda globally. Constraint: < gamma_L dF/dLambda > = -1/(2K). Default: the q^6 branch of f (q <= 1/2) where
dF/db = -4 c6 Pi^6 / b^5, c6 = 122363904/44610575; F's other branch (q >= 1) has dF/db = 0. Computed: the size of the
coefficient K L*^2 b / c^2 at the record's L* = 25 pc and rho_DE. Expected TUNED (L*, FITTED, and an unknown
<Pi^6>).

**T7 LOCAL a0 FIELD (own).** a0 -> sigma(x), Lagrangian -N sigma^2/(2K) + (sigma^2/K) j(|A|/sigma), no kinetic term,
N = 32 pi (the value T3 needs). Local algebraic equation sigma [2 j(u) - u j'(u) - N] = 0. Computed: the background
solution and the galaxy solution u*; a0_local = g / u*. Expected EXCLUDED (background sigma = 0, law broken).

**T8 ONE-LOOP VACUUM (own).** Lambda as the one-loop vacuum energy of the clock / polarization fluctuations with the
cutoff set by the law's scale. Needs Planck's constant: EXCLUDED, no number computed.

## 4. Known answers (all must pass in the main run)

- KA0: K0 line 63 of udp1.py reads 0.5 + sqrt(0.25 + 1.0 / y) (string check).
- KA1: max_P [P A - W(K P)] = (a0^2/K) j(A/a0) (sympy).
- KA2: static limit mu(u) = 1 - 2 J'(u^2) = u/(1 + u), and g^2/(a0 + g) = g_N from it (sympy).
- KA3: the T1 minisuperspace constraint with J = -Lambda/(2 a0^2) constant returns 3 H^2 - Lambda = 8 pi G rho (sympy).
- KA4: canonical h at kappa = 1/2 equals sqrt(32 pi / 3) = 5.7888 from the record numbers (H0 67.4, Omega_Lambda
  0.685, a0 canonical) to 1e-3; the alt footing's kappa at a0 alt is 1/2 on rho_crit to 1e-3.
- KA5: T1 roots by the two routes agree to 1e-6 relative.

## 5. Mutation twin

`--mutate` halves W's normalisation (a0^2 / (2K) in place of a0^2 / K). KA2 must fail (mu becomes 1 - j'(u)/(2u)), the
script must exit 1 and write `*_MUTATE.out` / `*_MUTATE.json` separately.

## 6. Scripts and outputs

`aoc1_candidates.py` (all candidates, light: sympy / mpmath / scipy, under a minute), run as `nice -n 15 python3 -I -B`;
outputs `aoc1_candidates.out` / `.json` and `_MUTATE` twins. Prior art in `PRIOR_ART.md` (public abstract pages only,
generic search terms; memory citations PROVISIONAL). Result in `RESULT.md`. Lean only if an algebraic identity is
central to an in-band output.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
