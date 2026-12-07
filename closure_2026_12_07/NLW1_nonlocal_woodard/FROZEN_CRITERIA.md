# NLW1 criteria: the Ricci-tensor nonlocal cell (Deffayet-Woodard), graded at four stage-1 gates (FROZEN; committed alone before any number)

Lane: the owner said "Yes, open both" (CAN2 and NLW1). FPP2 (`closure_2026_12_07/FPP2_open_cells_O3_O6/RESULT.md`) closed
every nonlocal term entering through the Ricci scalar (O3: Phi + Psi = 2 Phi_N, lensing unboosted) and left the
Ricci-tensor / Einstein-tensor nonlocal cell (Deffayet-Esposito-Farese-Woodard class, "DEW") OPEN. FQ1
(`closure_2026_12_07/FQ1_fq_route/RESULT.md`, item 5b) showed the main trap for any single-scalar switch: the FRW
background enters the same scalar the law's switch reads (Q_FRW / Q_static(a0) = 147 / 101) and switched f(Q)'s law
off. NLW1 grades the DEW cell's current representative against the same trap.
Id check: `ls closure_2026_12_07/` and `git log --all --oneline | grep -i NLW` show no NLW1.

kappa = 1/2 FITTED (and 5.41). Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Law:
g^2/(a0 + g) = g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), y = g_N/a0; AQUAL form mu(x) = x/(1 + x), x = g/a0. Form B, rule 6
and P9 stay ADOPTED. Not theory closed. **Adopts nothing.** The record's own cold component is "cold dark energy"; the
paper's pressureless mimetic component is called here "the mimetic dust term" (the paper's own word for it is quoted
only as the paper's).

## 0. What was read (before freezing; no NLW1 number)

Fetched from arXiv 2026-12-07, converted to text, read as marked:
- **Primary. Deffayet & Woodard, arXiv:2512.10513v2** (30 Apr 2026), "A Nonlocal Realization of MOND that Interpolates
  from Cosmology to Gravitationally Bound Systems". **FULL TEXT READ** (all 22 pages, both appendices). Journal
  reference on the arXiv abstract page: **JCAP 04 (2026) 081**, DOI 10.1088/1475-7516/2026/04/081 (the claimed JCAP
  reference is CHECKED).
- **Deffayet, Esposito-Farese & Woodard, arXiv:1405.0393** (PRD 90, 064038), "Field equations and cosmology for a class
  of nonlocal metric models of MOND". **FULL TEXT READ for sections I, IV, V** (definitions of Y[g], X[g], u^mu,
  the a0 -> D.u/6 pi variant, and the authors' own note that a0 -> alpha[g] "is likely to vanish within gravitationally
  bound systems"). Sections II-III (general field equations) skimmed, not re-derived: PROVISIONAL where used.
- **Deffayet, Esposito-Farese & Woodard, arXiv:1106.4984** (PRD 84, 124054), "Nonlocal metric formulations of MOND with
  sufficient lensing". Full text fetched; **read at section-heading / keyword level only**. Everything cited from it is
  PROVISIONAL.
- Kim, Rahat, Sayeb, Tan, Woodard, Xu arXiv:1608.07858 ("Determining Cosmology for a Nonlocal Realization of MOND") and
  Tan & Woodard arXiv:1804.01669: **title / citation level only** (cited by 2512.10513 for Z = 0 at z ~ 0.0880 and for
  the perturbation stability claim). PROVISIONAL.
- Barvinsky arXiv:1311.3111 (mimetic perturbations: no ghosts, instabilities or runaways): **cited by 2512.10513 only**,
  not read. PROVISIONAL.
- Maggiore's RT model (secondary): **not graded**. It carries no acceleration scale (its only scale is m ~ H0 in
  m^2 box^-1 R-type terms), so it cannot carry the law in the static limit; noted as a structural reading only.

## 1. The model, written out (from 2512.10513; conventions converted to the record's)

Paper's metric signature (-,+,+,+), static weak field ds^2 = -(1 + 2 Psi_DW) c^2 dt^2 + (1 + 2 Phi_DW) dx^2. Record:
ds^2 = -(1 + 2 Phi) c^2 dt^2 + (1 - 2 Psi) dx^2, so **Phi = Psi_DW (dynamics), Psi = -Phi_DW (space part)**.

Action: S = S_GR + S_matter + int d^4x sqrt(-g) L_MOND, with
- L_MOND = -(a0^2 / 16 pi G) M[g]                                                     (paper Eq. 31)
- u_mu = d_mu phi, g^{mu nu} d_mu phi d_nu phi = -1, phi(t = 0, x) = 0 (end of inflation) (Eq. 5; geodesic, irrotational)
- X[g] = box^-1 (R_{ab} u^a u^b), box^-1 retarded with X = dX/dt = 0 on t = 0             (Eq. 26)
- Z[g] = (4 c^4 / a0^2) g^{mu nu} d_mu X d_nu X                                          (Eq. 27)
- f(Z) = (1/2) Z exp(-sqrt|Z| / 3), small Z: f = Z/2 - Z^{3/2}/6 + O(Z^2)               (Eqs. 29-30)
- d_mu[sqrt(-g) u^mu M] = -d_mu[sqrt(-g) u^mu f(Z)], M(0, x) = 45 / sqrt(det g_ij(0, x))  (Eq. 33)
- the mimetic dust density rho[g]: d_mu(sqrt(-g) u^mu rho) = 0, rho(0, x) = rho0 / sqrt(det g_ij(0,x)),
  rho0 = 45 a0^2 / (16 pi G)                                                              (Eq. 9)

**Exact identity (derived here from Eqs. 9 and 33, to be printed in the result as a reading):** (M + f) and 45 rho/rho0
obey the same first-order transport equation with the same initial data (Z(0) = 0 because X and dX/dt vanish there, so
f(Z(0)) = 0). By uniqueness, M = 45 rho/rho0 - f(Z) everywhere, so L_MOND = -rho + (a0^2/16 pi G) f(Z): the model is
the mimetic dust term plus the DEW-2011 MOND term, added. The paper's statement that M "is pushed towards -f" in bound
systems is this identity with the dust term neglected.

**Static weak-field reduction (record convention; to be CHECKED in sympy, control K2).** R_00 = nabla^2 Phi at linear
order, so X -> Phi and Z -> 4 x^2 with x = c^2 |grad Phi| / a0 = g/a0. With GR's static quadratic Lagrangian
L_GR = (c^4/8 pi G)[(grad Psi)^2 - 2 grad Phi . grad Psi] - rho c^2 Phi, adding (a0^2/16 pi G) f(Z):
- Psi-variation: Phi = Psi (the MOND term does not depend on Psi at this order) -> **lensing as boosted as dynamics**
  (gamma = 1; MGMI1's eta = 0 row);
- Phi-variation: div[(1 - 2 f'(Z)) grad Phi] = 4 pi G rho / c^2, i.e. **AQUAL with mu_eff(x) = 1 - 2 f'(4 x^2)**.
For the paper's f: mu_DW(x) = 1 - exp(-2x/3)(1 - x/3).
**The law inside the class:** mu = x/(1+x) requires f'(Z) = 1/(2 + sqrt Z), i.e.
f_law(Z) = 2 sqrt(Z) - 4 ln(1 + sqrt(Z)/2) on Z >= 0, whose expansion is Z/2 - Z^{3/2}/6 + ..., the paper's Eq. 29.
The law fixes f only on Z >= 0.

**FRW reduction (paper's appendix 7; CHECKED in sympy, control K0).** u = (1, 0), R_ab u^a u^b = -(3/c^2)(H^2 + Hdot),
box f(t) = -(1/(c^2 a^3)) d_t(a^3 fdot), so Z_FRW = -Zc with
sqrt(Zc(z)) = (6 c H0 / a0) (1+z)^3 |I(z)|, I(z) = int_z^inf dz' [Om_r (1+z')^4 + Om_m (1+z')^3 / 2 - Om_L] /
((1+z')^4 E(z')). Cosmology: H0 = 67.4 km/s/Mpc, Om_m = 0.315, Om_r = 9.1e-5, Om_L = 1 - Om_m - Om_r (information at
H0 = 73). Footings change only a0 in the prefactor.

**Embedding (the FQ1 trap here).** box^-1 is linear and the source R_ab u^a u^b of a galaxy inside FRW is the sum of
the cosmic and static pieces (cross terms O(H Phi)), so X = X_c(t) + X_s(x). In the rest frame of the galaxy
Z_tot = 4 x^2 - Zc(z) + (cross term from the galaxy's comoving drift, relative size ~ 2 sqrt(Zc) (2x) (H r / c),
to be printed). The retarded Green's function weights the past light cone by r dr, so X_c(t) inside a bound region is
set by cosmological distances and is not erased by local virialisation. The static equation in a galaxy at epoch z is
therefore AQUAL with mu_eff(x; z) = 1 - 2 f'(4 x^2 - Zc(z)).
**Structural fact (to be stated with its proof in the result):** for any f that is smooth at -Zc != 0,
mu_eff(x; z) -> 1 - 2 f'(-Zc) + O(x^2) as x -> 0, so mu proportional to x (deep MOND, flat curves, BTFR) is impossible
unless Zc(z) = 0 or f is non-analytic exactly at -Zc(z).

## 2. Gates (one word each, both footings, never pooled)

The law's f on Z < 0 is not fixed by the static law; three branches are graded, never pooled:
**DW** (the paper's f, Eq. 30, all Z); **E1** (f_law on Z >= 0, the paper's cosmological branch f = (Z/2) exp(-sqrt|Z|/3)
on Z < 0; f and f' continuous at 0); **E2** (even f': f'(Z) = 1/(2 + sqrt|Z|) on both signs).

**(i) Static weak limit (Zc = 0, asymptotically Minkowski).**
- (a) The paper's f: print max |log10(nu_DW(y)/nu(y))| over y in [0.01, 100] (spherical, mu_DW solved by bisection,
  xmu increasing checked). Word for the paper's f: **OTHER INTERPOLATION** if > 0.05 dex, **THE LAW** if <= 0.05 dex.
- (b) The law inside the class: sympy shows d f_law/dZ = 1/(2 + sqrt Z), 1 - 2 f_law'(4x^2) = x/(1+x) exactly, and
  f_law's expansion matches Eq. 29 through Z^{3/2}. Spherical Plummer (M = 1e10 Msun, b = 1 kpc, r 0.1-300 kpc): max
  relative residual of g vs nu(y) g_N <= 1e-8. **ADMISSIBLE / PASSES** if both hold, else **FAILS**.
- (c) Lensing: sympy, the reduced static Lagrangian's Psi-equation gives Phi = Psi with the MOND term present ->
  gamma = 1 -> MGMI1's eta = 0 row (inside the KiDS window): **HOLDS**; if Phi != Psi: read the MGMI1 row it maps to.
- Item (i) word = (b) and (c): **PASSES** if (b) PASSES and (c) HOLDS. (a) is printed beside it.

**(ii) FQ1-style embedding.**
- Print Zc at z = 0, 0.0880 (paper's zero), 0.1, 0.25, 0.5, 1, 2, and the zero-crossing redshift, per footing.
- Solve the spherical static equation x mu_eff(x; z) = y for DW, E1, E2 at y = 0.01, 0.1, 1 (unique root checked;
  if x mu_eff is not increasing, print NOT WELL-POSED for that branch and epoch). Print nu_eff = x/y and
  Delta = log10(nu_eff/nu(y)).
- (ii-a) today: **LAW LOST TODAY (FAILS)** if |Delta(y = 0.1, z = 0)| > 0.1 dex for every one of E1 and E2 (the law's
  branches); **LAW KEPT TODAY** if <= 0.1 dex for either. DW's branch printed as information (it is not the law even at
  Zc = 0).
- (ii-b) drift: **a0 DRIFTS (FAILS)** if |Delta(y = 0.1, z = 0.5)| > 0.1 dex for both E1 and E2; else **NO DRIFT
  AT z = 0.5**. Information: the full z table and the epoch window over which |Delta(0.1)| <= 0.1 dex.
- Item (ii) word: **FAILS** if (ii-a) or (ii-b) FAILS, else **PASSES**.

**(iii) Cassini Q2 (EFE quadrupole), CQ2X1's primary solver (read-only import of `q2_aqual_new` through
`CQ2X1_cassini_efe_quadrupole/cq2x1.py`'s path set-up), g_ext = 1.778e-10, Hees 2014 line 9.0e-27 s^-2.**
- The record's law at Zc = 0 (the static limit item (i) certifies): mu_eff = x/(1+x), i.e. CQ2X1's mu_1. Control: q
  reproduces CQ2X1's 0.2642 / 0.2221 within 1e-3. **FAILS (CASSINI)** if Q2 > 9.0e-27, else **PASSES**.
- Information (not the word): DW's f at Zc = 0 and at Zc(z = 0); E1 and E2 at Zc(z = 0); each with well-posedness
  (x mu increasing, mu > 0) checked first. If DW's f passes Cassini, its SPARC G10a rms on SPD1's grader is printed
  only if CQ2X1's grade_k path runs in under 10 minutes; otherwise noted as not run.

**(iv) Information (a reading, not a word).** Does the retarded memory separate spirals from ellipticals and X-COP
clusters without a hand-inserted rule 6? Read from the model's structure: the MOND term is algebraic in the
instantaneous Z (the static X_s converges within a light-crossing time), the cosmic memory enters only through Zc(z)
(the same for every system at one epoch), and the mimetic dust term carries formation history. A number is printed
only if a clean one exists (for example the ratio of the dust term's mean density today to baryon densities in each
class); otherwise the reading is stated as structural.

**Also (PROVISIONAL, not graded):** GW speed (the paper: Z carries two Ricci factors, which vanish for vacuum gravitational
waves; the cosmic X_c(t) makes the second-order tensor action non-zero, size estimated by hand only); DOF / ghosts
(retarded box^-1 with null initial data adds no initial data; the mimetic sector cited as ghost-free via Barvinsky;
the field equations come from the retarded-variation prescription, not an ordinary action principle).

**Final word** = the first gate that FAILS in order (i), (ii), (iii), with every failing gate listed; else SURVIVES
STAGE 1.

## 3. Controls
- K0 (sympy, FRW): R_ab u^a u^b = -(3/c^2)(H^2 + Hdot) and box f(t) = -(1/(c^2 a^3)) d_t(a^3 fdot) (paper Eqs. 44-45).
- K1 (paper's numbers): with Om_r = 1e-4, Om_m = 0.3, Om_L = 0.7, the zero of I(z) lies at z = 0.0880 +- 0.003 (paper,
  citing Kim et al.), and (6 c H0 / a0) sqrt(Om_r) = 1/3 within 5 % at the paper's cH0 = 6.6e-10, a0 = 1.2e-10.
  Also Zc from the t-integral (Eq. 47, by ODE in t) agrees with the z-integral (Eq. 51) to 1e-6 at z = 0 and 1.
- K2 (sympy, static): with f = 0 the reduced Lagrangian gives Newton (mu = 1, Phi = Psi); with f = Z/2 alone the
  Phi-equation's linear term cancels (mu_eff = 0 at linear order), as the paper states.
- K3: Zc = 0 in (ii) returns nu_eff = nu for E1 and E2 within 1e-8.
- K4: CQ2X1's q for mu_1 reproduced (as in (iii)); Newton (mu = 1) gives |q| <= 1e-6.

## 4. MUTATE (must flip words; the MUTATE run exits 1 when it bites)
- M1: Zc forced to 0 in (ii) -> (ii-a) and (ii-b) both read LAW KEPT / NO DRIFT (word flips to PASSES).
- M2: sign of the MOND term flipped (mu_eff = 1 + 2 f') -> (i)(b) FAILS.
- M3: the law's mu replaced by mu_2 = x/sqrt(1 + x^2) in (iii) -> Q2 changes by more than 50 % (bites the solver input).

## 5. By-hand expectations (written before any number)
- (i) The paper's f is an exponential-type interpolation: mu_DW(1) = 1 - (2/3) e^{-2/3} ~ 0.66 vs 0.5 for the law, and
  mu_DW exceeds 1 (sub-Newtonian by ~ 2 %) near x ~ 6: **OTHER INTERPOLATION**, ~ 0.1 dex off near y ~ 1. The law is
  admissible (f_law above): **(i) PASSES**, lensing **HOLDS** (Phi = Psi).
- (ii) The integrand is negative after z ~ 0.67 and |I(0)| ~ 0.04, so sqrt(Zc(0)) ~ 42 x 0.04 ~ 1.7 (canonical),
  ~ 1.4 (alt): **Zc(0) ~ 2-3**, comparable to the static Z = 4 at x = 1 and well above Z_s ~ 0.55 at y = 0.1. Expect
  **LAW LOST TODAY**, about -0.3 dex at y = 0.1, and Zc(0.5) ~ 20: galaxies at z = 0.5 essentially Newtonian
  (**a0 DRIFTS**). (ii) **FAILS**.
- (iii) The law's static limit is CQ2X1's mu_1: Q2 = 3.114e-26 / 3.480e-26, **FAILS (CASSINI)**. DW's own f approaches
  Newton exponentially, so its Q2 is expected far below the line (information).
- (iv) Expect no memory separation in the MOND term; any separation comes from the mimetic dust term clustering, which
  is a halo-like ingredient the paper does not treat inside galaxies.
- Final word expected: **FAILS AT (ii)** (also (iii) for the law's f).

Runs: one thread (OMP_NUM_THREADS=1), nice 15. Lean: `decide` on printed scaled integers vs the lines, `NLW1.lean`
exit 0; `NLW1_MUTATE.lean` (a planted false claim) exit 1. Commits: explicit paths only.
