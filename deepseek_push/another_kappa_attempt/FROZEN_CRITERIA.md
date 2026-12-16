# ANOTHER_KAPPA — frozen criteria (committed before any script, Lean file, or number)

Lane `deepseek_push/another_kappa_attempt`. Information only; adopts nothing; changes no gate
word. `kappa = 1/2`, `5.41` and `L*` remain **FITTED**; footings never pooled (canonical
a0 = 9.360324825e-11, alt 1.131203541e-10 m/s²; constants c = 299792458, G = 6.67430e-11,
H0 = 67400 (m/s)/Mpc, Omega_Lambda = 0.6847 canonical / 1.0 alt,
Mpc = 3.0856775814913673e22 m — the record's A0_PREFACTOR charter constants).

## The question and the closed classes (read before this file)

Every class on the record is closed for a derivation of the law's kappa: horizon geometry/first
law (outputs rational multiples of Z = sqrt(8 pi/3) = 2.894405: kappa_sg = Z, Z/2,
Z/(2 pi) = 0.460659, ...); the action zero-mode (kappa_closure k01-k04; KAPPA_ACTION 2026-12-09);
channel count / slip (KAPPA_SLIP, KAPPA_DHOST, KAPPA_TWOFLUID, KAPPA_CLOSURE 2026-12-09);
formation / fold / capacity (FINAL-6, FINAL-16, FINAL-17, FINAL-18, FINAL-19); the one-integer
reduction (GF1/GF2) with n = 2 open. This lane does not re-open any of them.

## The new class attempted: the statistical-moment (fluctuation) class

New principle, fixed here before any computation — **P-G (Gaussian thermal fluctuation)**:

> The vacuum acceleration field is an isotropic three-dimensional Gaussian field (the
> maximum-entropy distribution of three independent Cartesian components at fixed dispersion);
> its mean magnitude is the de Sitter thermal acceleration a_T = k_B T_dS c / hbar; the MOND
> scale a0 is its root-mean-square magnitude.

Declared consequences to test exactly:
- **G1**: for X ~ N(0, sigma² I_3), E|X| = sqrt(8/pi) sigma and sqrt(E|X|^2) = sqrt(3) sigma;
  ratio R_3 = sqrt(3 pi / 8) exactly.
- **G2**: a_T = c²/(2 pi L_dS) = c H_Lambda/(2 pi) = Z/(2 pi) * c sqrt(G rho_Lambda);
  a0 = R_3 a_T = (1/2) c sqrt(G rho_Lambda) exactly, i.e. kappa = 1/2 with no chosen constant.
- **G3**: dimension census: for the d-dimensional Gaussian
  R_d = sqrt(d/2) Gamma(d/2)/Gamma((d+1)/2), kappa_d = R_d Z/(2 pi); only d = 3 equals 1/2
  exactly (d = 1 gives 1/sqrt(3), d = 2 ~ 0.51985, d = 4 ~ 0.4901, ...). The exact landing on
  1/2 selects 3 spatial dimensions.
- **G4** (a new obstruction, independent of P-G): if a derivation produces kappa = N Z with N
  rational (any "count"), then kappa != 1/2 (it would make pi rational). More generally, among
  N = alpha pi^m with alpha algebraic and m rational, N Z = 1/2 forces m = -1/2 and
  alpha = sqrt(6)/8, i.e. N = sqrt(3/(32 pi)) = sqrt(6)/(8 sqrt(pi)). Every successful
  algebraic-factor derivation must carry a pi^{-1/2}; every rational count and every rational
  power of pi is excluded. (The rational-N theorem is Lean-certified with `irrational_pi`; the
  pi^m statement rests on pi's transcendence (Lindemann) and is checked symbolically/numerically.)

## Words (declared)

- **P-G**: `CONDITIONAL` if G1-G3 certify exactly and the premise P-G is a named statistical
  principle that is NOT derived from the framework's action; `DERIVED` only if the action
  itself forces the 3D Gaussian statistics with mean a_T (not claimed here); `NO-GO` if the
  identities fail.
- **Obstruction**: `NO-GO (rational / pi-power class)` for G4 if exact in sympy and the Lean
  rational-count theorem compiles with standard axioms.
- Headline word: `CONDITIONAL-NEW-PRINCIPLE, OBSTRUCTION CERTIFIED, kappa = 1/2 still FITTED`.
  The lane adopts nothing and changes no gate word.

## Independence test (declared)

Replace the law's kappa by 0.4 (MUTATE run): the derivation output 1/2 must not move (P-G does
not read kappa_law) and the prediction then misses the law's target by 25 % — that is the
falsifier. MUTATE also flips the Gaussian dimension to d = 2 in the landing check, which must
FAIL the exact 1/2 landing (kappa_2 = 0.51985). Declared expectation: MUTATE exits nonzero with
exactly the declared check(s) failing.

## Checks the script must print (measured value and threshold separately)

- **C1** dictionary & footings (sympy exact; both footings reproduce the record's a0).
- **C2** target N* = 1/(2Z) = sqrt(3/(32 pi)) = sqrt(6)/(8 sqrt(pi)), exact and numeric.
- **C3** rational-count impossibility (exact implication + rational grid; PASS if the
  implication is exact and no rational in the grid hits 1/2 within 1e-12).
- **C4** pi-power classification over m in (1/2)Z cap [-3,3]: only m = -1/2 makes
  alpha^2 = 3/(32 pi^(2m+1)) rational (3/32); table of alpha^2 and rationality.
- **C5** Gaussian moments by quadrature (epsabs=0) vs exact to 1e-10 relative: E[R], E[R^2],
  R_3.
- **C6** landing identity: sympy residual 0 for a_T R_3 - (1/2)c sqrt(G rho) on both footings.
- **C7** dimension census d = 1..6: kappa_d; which equal 1/2 exactly (only d = 3).
- **C8** alternative standard distributions (1D half-normal, 2D Rayleigh, exponential magnitude)
  and the variance-mean reading: table of kappa; none exact 1/2.
- **C9** independence / MUTATE as declared.
- **C10** empirical window: record combined kappa = 0.5301 +- 0.0374 from k05's two
  measurements (recomputed inverse-variance from BTFR 0.465 +- 0.076 and distance-free
  0.551 +- 0.043); prediction 0.5 sits at -0.81 sigma; rivals 0.460659, 0.482401; no claim of
  discrimination.
- **C11** record census (text check over named committed files): the closed-class reports carry
  no occurrence of the 3D-Gaussian moment ratio as a kappa source; a hit is reported, not hidden.

## Honest scope (not subject to a later edit)

P-G is an identification of a0 with a statistical moment; it is not derived from the v3s action,
which has no khronon fluctuation spectrum at T_dS in the record. The lane therefore cannot and
will not claim kappa is derived. What it adds: a new exact landing (the 3D Gaussian rms/mean
ratio is the entire 8.5 % gap between P-T's 0.460659 and 1/2), a new obstruction theorem, and a
falsifiable target relation a_T = a0 sqrt(8/(3 pi)).
