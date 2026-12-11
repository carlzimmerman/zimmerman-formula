# BHS1 addendum A8 — equation-level locator for Hilbert's variation (frozen criteria)

This file is committed ALONE, before any A8 edit, build or number.

- **Decision.** Carl's decision (2026-12-11): open addendum A8 to BHS1 and give `HilbertIntegrated` an
  equation-level locator. Lean certifies.
- **Why.** DRV1 A18 (8b48745610) kept S18 OPEN only because A7's locators were section-level (D45).
- **Scope.** Information only: adopts nothing, changes no gate word, edits no DRV1 file (a patch is written
  instead). kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED.

## 1. Source

Sean M. Carroll, "Lecture Notes on General Relativity", arXiv:gr-qc/9712019v1 (3 December 1997; the only version),
chapter 4 "Gravitation", printed pages 114-116.

- **Who read it.** The coordinating session read the equations below from the PDF text. This lane fetches nothing
  and commits no PDF. The equation content is taken from that reading (departure D52).
- **Equations used:**
  - (4.54)-(4.55): S_H = int d^n x sqrt(-g) R.
  - (4.56): delta S = (dS)_1 + (dS)_2 + (dS)_3, with
    (dS)_1 = int sqrt(-g) g^mn delta R_mn, (dS)_2 = int sqrt(-g) R_mn delta g^mn, (dS)_3 = int R delta sqrt(-g).
  - (4.60): delta R^r_mln = nabla_l delta Gamma^r_nm - nabla_n delta Gamma^r_lm.
  - (4.61): (dS)_1 is the integral of a covariant divergence, and it vanishes by Stokes for variations that vanish
    at infinity.
  - (4.65): delta sqrt(-g) = -(1/2) sqrt(-g) g_mn delta g^mn.
  - (4.66): delta S = int d^n x sqrt(-g) (R_mn - (1/2) R g_mn) delta g^mn.
  - (4.67): the functional derivative form.
- **Excluded.** The printed (4.57) has an index typo and is not used.

## 2. Tasks

1. Put this locator in the docstring of `HilbertIntegrated` (`BHS1/Stationary.lean`) and in RESULT_A8.md. Also put
   it in `HilbertVariation` (`BHS1/Variations.lean`), because its docstring still carries only the A6 wording.
2. Compare `HilbertIntegrated` with (4.66) term by term, and list every point where it is stronger or weaker:
   - the measure and sqrt(-g);
   - the variable varied (inverse metric G^mn = g^mn);
   - the index contraction;
   - the Ricci convention of `Ric` against the Riemann/Ricci convention under (4.60);
   - the Lambda term, through Lean's own Jacobi lemma `Sg_line` = (4.65);
   - the normalisation 1/(4K);
   - the class of variations (compactly supported, smooth, inside the chart domain, against "vanish at infinity");
   - symmetry of delta g^mn.
3. If the premise is stronger than (4.66) in a way a hypothesis can remove, add that hypothesis and say so. Example:
   Carroll's delta g^mn is symmetric, while Lean's delta G may not be. If the premise is weaker or differently
   normalised, say exactly how.
4. Rebuild `lake build BHS1` and rerun the axiom check: standard axioms, zero sorry. Rerun the A7 MUTATE twin
   (exit 1). Re-read lakefile.toml before any edit to it; none is expected.
5. Write a DRV1 patch, not applied.

## 3. Words

- **LOCATOR EXACT**: `HilbertIntegrated` is (4.66) with the Lambda term added through Lean's `Sg_line`, times
  1/(4K), restricted to a subclass of Carroll's variations, with no extension. S18 then reads PROVED MODULO HILBERT
  (cited by equation: Carroll gr-qc/9712019 (4.66); D41 proved).
- **LOCATOR WITH STATED DIFFERENCES**: as above, but with a difference that cannot be removed. The difference is
  named.
- **MISMATCH**: the premise asserts something (4.56)-(4.67) do not give, for example a sign or a factor. The mismatch
  is named, and S18 stays as A7 left it.
- **Guess:** LOCATOR EXACT, after a symmetry hypothesis on delta G^mn is added.
