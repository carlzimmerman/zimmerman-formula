# FPC1 addendum A4 — the khronon charge's conservation at function level (FROZEN CRITERIA)

Lane FPC1, addendum A4, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. Committed alone, before `FPC1_A4.lean` exists.

## Question

SPINE3 (deepseek_push/AGENTS_2026_12_10/SPINE3/RESULT.md, F1, sections 2 and 4) left OPEN in Lean the identity
"xi equation = - (d_t N + div J)", J = xi_x N, on ZBS2's carrier (psi = Phi - xi_t - |grad xi|^2/2); ZBS2's sympy
check gives residual 0. Does the identity hold at function level, with ELxi DERIVED from the Lagrangian?

## Targets (Lagrangian exactly as ZBS2 states it; ZBS2 is the record where SPINE3 differs)

- C1 (1+1): fields functions of (t, x). The Lagrangian an explicit function of its jet variables; each jet partial
  obtained by a `HasDerivAt` proof; ELxi assembled by the standard formula (alternating total derivatives, second
  order). Prove pointwise d_t N + d_x J + ELxi = 0 (ZBS2's normalisation) and 2 (d_t N + d_x J) + ELxi2 = 0 for the
  doubled Lagrangian (SPINE3's). ELxi defined as -(d_t N + d_x J), or the identity as a hypothesis: forbidden.
  Plus a consistency theorem: an explicit instance, fields non-constant in t and in x, meeting every hypothesis.
- C2 (if cheap): the Phi EL expression equals Lap Phi / K - rho_b - N (doubled: 2(...)), same discipline.
- C3 (3+1): x in R^3 in components, flux xi_i N, divergence = sum of three partials. If too heavy, stop at C1 and
  say where; the statement is not weakened.
- C4: identify the term SPINE3's hand-given jet chain rule got wrong, against its section 4 residual.

## Status words

PROVED (smoothness hypotheses only, mixed partials derived or not needed); PROVED (PARTIAL: <exact hypothesis>) if
symmetry of mixed partials or any other extra is assumed; NOT PROVED (<obstacle>); REFUTED (<residual>) if the
function-level identity is false — then no definition is adjusted to rescue it.

## Checks

- `#print axioms` for every theorem into `fpc1_a4_axioms.out`: only propext, Classical.choice, Quot.sound; any
  sorryAx = NOT PROVED. No `sorry`, `axiom`, `native_decide`; targeted Mathlib imports, never ChainCert.
- MUTATE twins under `mutate/`, each must FAIL to compile (`fpc1_a4_mutate.out`): A4-M1 J = -xi_x N; A4-M2 factor 2
  replaced by 1 (doubled Lagrangian); A4-M3 psi = Phi - xi_t (no quadratic term). A twin that compiles is reported.
- `fpc1_a4_check.py` (one short sympy script, sympy's own Euler-Lagrange routine): residual of C1 (expect 0) and of
  the three twins (expect non-zero). No sweeps, solvers or web.

## Scope

The result concerns the charge's conservation only. The clock sector's zero stress on the expanding background stays
a cited step; kappa, 5.41 and L* are untouched.
