# CTS1 Lean result (section 2 targets L1-L4 and the four twins)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

**Word: SPLIT GROWTH LAW PROVED** (L1-L4 all proved; the four twins fail on their planted claims).

File `CTS1.lean`, namespace `CTS1`, imports `DJN1_A1`, `Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv`,
`Mathlib.Analysis.SpecialFunctions.Sqrt` (no ChainCert, no bare Mathlib). Object: DJN1 A1's `Lm K m W`, whose
stiffness is evaluated at the clock's phase at the event, `m (f.theta t x)`; its EL theorems are reused unchanged.
Standing hypotheses for L1/L2 (as in DJN1 A1): `hm : ∀ r, m r ≠ 0`, `hm1 : ∀ r, HasDerivAt m (m1 r) r`,
`hW : ∀ p, HasDerivAt W (W1 p) p`, fields `SmF f`, linear response `hlin : ∀ p, W1 p = K * p`,
EL_P = 0 eventually near x along x at time t, EL_rho = 0 at (t, x).

## Theorems
- `Sxx_linear` (helper): under hlin and EL_P near x, S_xx = K P_x.
- L1 `helmholtz_m`: S_xx - m(theta) S = K N. No K != 0 needed.
- L2 `carriers` (adds K != 0): rho = -(m(theta)/K) S and P_x = S_xx / K.
- L2 `clock_force_linear`: term-mode application of `DJN1A1.eom_linear` (hypotheses hm, hm1, hW, hW1, K != 0, hlin,
  EL_P near x, EL_Phi at the event): d_x(v_t + v v_x) = -K (rho_b + rho). Nothing redefined.
- `hasDerivAt_Acos`, `hasDerivAt_Bsin` (helpers): derivatives of A cos(k y), B sin(k y).
- L3 `mode_solves` (m > 0; any K, k, n): with S(y) = -(K n/(k^2+m)) cos(k y), N(y) = n cos(k y),
  deriv (deriv S) x - m S(x) = K N(x).
- L3 `shares` (m > 0): m/(k^2+m) + k^2/(k^2+m) = 1, 0 < m/(k^2+m), m/(k^2+m) <= 1, and m/(k^2+m) = 1 iff k = 0.
- L3 `single_fluid_sign` (m > 0, k^2 > m): 1 - k^2/m < 0. `split_sign` (m > 0): 0 < m/(k^2+m) for every k.
- `lamRoot fb fc c` (def): ((fb + c fc) + sqrt((fb + c fc)^2 + 4 fb fc (1 - c)))/2, the larger root written out.
- `disc_nonneg`, `lamRoot_eq` (helpers; fb, fc > 0, c <= 1): discriminant >= 0; lam^2 - (fb + c fc) lam - fb fc (1-c) = 0.
- L4 `growth_root` (fb > 0, fc > 0, fb + fc = 1, 0 <= c <= 1): the root equation, fb <= lam, lam <= 1, lam = 1 iff c = 1.
- L4 `growth_eigen` (fb, fc > 0, c <= 1): fb fc + fc (lam - fb) = lam fc and fb fc + c fc (lam - fb) = lam (lam - fb),
  i.e. (fc, lam - fb) is an eigenvector of [[fb, fc], [fb, c fc]] with eigenvalue lam.

## Counts and axioms
- 15 declarations (14 theorems, 1 def); 15 `#print axioms` lines, every one `[propext, Classical.choice, Quot.sound]`.
- sorryAx count 0, counted by `grep -E 'depends on axioms' CTS1.log | grep -c sorryAx` (axiom lines of the build log
  only, so header or comment text cannot be counted). Build log: 0 errors, 0 warnings. Source: 0 sorry,
  0 native_decide, 0 axiom declarations. Output in `cts1_axioms.out`.

## Twins (`mutate/`, each imports CTS1 only; output in `cts1_mutate.out`; no import or ambiguity error)
- M1, S_xx + m(theta) S = K N with the true proof: exit 1, `ring failed` at the final linear_combination.
- M2, m/(k^2+m) > 1 for m > 0: exit 1, `linarith failed` (from `shares`: share <= 1).
- M3, lamRoot fb fc 0 = 1: exit 1, unsolved goal `0 = 1` after rewriting by `growth_root`'s iff.
- M4, the force law with rho_b + N in place of rho_b + rho: exit 1, type mismatch against `clock_force_linear`.

## Build
`bash build_cts1.sh <tmp>` rebuilds FPC1_A6, DJN1, DJN1_A1 and CTS1 from source (paths from the repository root,
LEAN_NUM_THREADS=2), then writes both .out files. The recorded outputs come from a full rebuild from source; oleans
built earlier for DJN1 were used only while drafting.

## Departures from the frozen text
1. L2 `carriers` carries K != 0 (both carriers divide by K); L1 holds without it.
2. L3 `mode_solves` drops K != 0: it holds for every K (a stronger statement).
3. L3 adds `c = 1 iff k = 0` (not in the frozen text; the brief asked for it).
4. L4 states "has a root" by exhibiting the explicit larger root `lamRoot` and proving its properties; the eigenvector
   rows are added. `growth_eigen`, `lamRoot_eq` and `disc_nonneg` do not need fb + fc = 1 or c >= 0 and omit them.
5. `clock_force_linear` needs W' differentiable (hW1, derivative W2) and EL_Phi at the event, as `eom_linear` does;
   the frozen text names no hypotheses for the restatement.
6. The stiffness slot is `m (f.theta t x)` (field `theta` of `DJN1.Fld`), as in `DJN1A1.lock_m`.
No frozen target turned out false.
