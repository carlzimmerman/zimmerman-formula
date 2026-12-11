# DRV1 addendum A14: frozen criteria (SOB1 A3 graded; form B's own flux with mu_K != 0)

Carl's decision (2026-12-10). Written and committed alone before any Lean module, script or number of A14. Information
only: adopts nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. Footings never pooled.

## Item 1: SOB1 A3 (criteria 33bf06dd4d, result 9d1c299c03) and rows S2b, S14b

- **Check before grading.** Rebuild `#print axioms` on SOB1 A3's eight cited theorems here, confirm `LiebermanC1` is a
  `def ... : Prop` (not an `axiom`) and enters only as a hypothesis, and confirm 0 sorry in `SOB1/Coco`, `NirFlux`,
  `Lieberman`. If any check fails, A3 is not applied and S2b's text is unchanged.
- **Reading 1 (A9's words as they stand; this is the row word).** A9 has PROVED, PROVED-DISCRETE,
  COMPLETE-WITH-NUMERICS, POSTULATE, FITTED, OPEN. A statement carried with an unproved classical theorem as a
  hypothesis is not PROVED under A9. Non-box domains (R^3 included) are not addressed. So **S2b stays OPEN**. Its
  residual text is narrowed: R3-H discharged for the a.e. strong form, given rho in H^1_0(Q); on boxes C^1 modulo
  Lieberman 1991 Thm 1.7; residual = non-box domains plus Lieberman's theorem. Counts unchanged.
- **Reading 2 (a new disclosed word, frozen here for A14 only, never applied to A9 retroactively).**
  **PROVED MODULO NAMED CLASSICAL THEOREM** means: every step is in Lean with standard axioms, except one theorem from
  the published literature, named with author, year and theorem number. That theorem is carried as an explicit
  `Prop` hypothesis whose statement is in the file, and its structure conditions are proved. It is applied to the
  sub-statement **S2b-box** (form B's AQUAL minimiser on a box: C^1 representative on interior sets, field equation
  a.e.). It is not applied to S2b, which also covers non-box domains. Reported beside reading 1, never in the counts.
- **S14b.** Expected unmoved: A3 is regularity of the static minimiser; S14b's residual is H-W / H-R / H-T on the
  graded shell with a Neumann inner face over complex scalars. Checked by reading A3's theorem statements against
  S14b's residual; the word stays OPEN unless a statement discharges one of H-W, H-R, H-T.

## Item 2: form B's own flux with mu_K != 0, on SOB1's boxes (Lean module `DRV1/FormBMass.lean`)

Energy on H^1_0(Q), g = 0 Dirichlet data: E_m(a) = int_Q c fB(|Grad a|/a0) - (m/2) ||U a||^2 + <rho, U a>, SOB1's
`Coef` K (any c, a0 > 0). The large-gradient modulus is kappa_K = 2c/a0^2 (flux K.Df = kappa_K muB(|w|/a0) w). With
SOB1's `formBCoef`, kappa_K = 1/(4 pi G). The EL is div(mu grad u) + (m/kappa_K) u = 4 pi G rho, so mu_K^2 = m/kappa_K.
The window m < kappa_K lambda_min is mu_K^2 < lambda_1.

- **T1 (abstract direct method with a compact mass term).** On l^2(iota), iota countable, with SOB1 `Weights` W whose
  sublevel sets are finite: Phi with a subgradient at every point and Phi(G a) - (m/2)||W.J a||^2 >= alpha||a||^2 - beta
  (alpha > 0) implies a global minimiser of Phi(G a) - (m/2)||W.J a||^2 + <r, a>. Route: SOB1's `weak_extract`; then
  W.J maps the weakly convergent subsequence to a norm-convergent one (finite head plus a tail <= R^2/M).
- **T2 (existence, form B).** For 0 <= m < kappa_K lambda_min, E_m has a global minimiser in H^1_0(Q). Coercivity
  uses fB(t) >= (1 - eps) t^2 - 1/eps. Weak EL of the minimiser:
  int <K.Df(Grad u), Grad z> - m <U u, U z> + <rho, U z> = 0.
- **T3 (converse, form B).** For m > kappa_K lambda_min, E_m is unbounded below along the first sine mode (fB <= t^2), so
  there is no minimiser.
- **T4 (uniqueness).** Predicted now: uniqueness FAILS for every 0 < m < kappa_K lambda_min at rho = 0.
  - E_m is even at rho = 0.
  - fB(t) <= (2/3) t^3 makes the gradient energy o(t^2) along t e. Dominated convergence gives E_m(t e1) < 0 = E_m(0)
    for small t, so every minimiser u is nonzero and -u is a second one.
  - If T4 does not compile, uniqueness is reported OPEN.
- **Words.** PROVED (existence, mu_K^2 < lambda_1) / PROVED (existence and uniqueness) / OPEN. Also the disclosed word
  **UNIQUENESS FAILS (PROVED, witness rho = 0)** if T4 compiles. Form B's mu_K != 0 statements on non-box domains stay
  OPEN.
- **MUTATE (predicted FAIL).** M1: T2 without the window hypothesis. M2: E_m has exactly one minimiser at rho = 0,
  0 < m < kappa_K lambda_min (false by T4; must not compile).
- A9 counts do not move under item 2: S2b's row is the mu_K = 0 field equation (A12 scope note). Item 2 extends A13's
  mu_K != 0 sector to form B's own flux.

## Hygiene

Standard axioms only, 0 sorry, `#print axioms` on every cited theorem. Explicit-path commits, lane-limited replay.
`lakefile.toml` is re-read before any edit and is not expected to need one (DRV1's globs). SOB1 / BHS1 / HCK1 / BFG1 /
V4K1 / V4K2 files are read-only. Peak RSS <= 6 GB, LEAN_NUM_THREADS=2. No Carl quotes. Verdict first.
