# FPC1 addendum A3 — SSG1's star hedgehog vs SKY1 / A2's (FROZEN CRITERIA)

Lane FPC1, addendum A3, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy. Committed
alone, before `FPC1_A3.lean` and `RESOLUTION_SSG1_A3.md` exist.

## Question

SSG1 (closure_2026_11_30, RESULT.md line 27; FROZEN_CRITERIA.md line 43) states a star's hedgehog as G M/(nu L*^2).
SKY1 (closure_2026_12_10, RESULT.md line 58) and FPC1 A2 (`gx_inner_limit`, `gx_le_inner`, chi0/(2 lam^2) = 1/L*^2)
state G M/L*^2. Which of these is it:

- SAME QUANTITY, DIFFERENT VARIABLES: one physical response written in different fields, sources, normalisations or
  definitions (e.g. which field's excess, which "nu"), with an exact map;
- DIFFERENT REGIMES: lone star vs star in a host field, or inside vs outside the linear regime, with a stated scope;
- ERROR IN <lane>: one statement is wrong for the quantity it names (then an erratum candidate, text only, awaiting
  Carl's decision; the erring lane's files are not edited).

Method: read both derivations and the code that prints SSG1's number (`ssg1_patch.py`, `hedgehog_over_x0`); re-derive
the large-q limit of the linear operator SSG1 inverts; check the map against SSG1's committed json numbers with a few
lines of arithmetic (no solver, no sweep). If the record cannot decide, say exactly what is missing.

## Lean target (`FPC1_A3.lean`, standalone, targeted Mathlib imports)

- Defs for the two hedgehogs as functions of G, M, L*, and the response parameter(s) used by each lane.
- The identity (or inequality / regime statement) relating them, with hypotheses that state the scope (linear
  regime about a host field x0 > 0, 0 < m < 1, L* > 0).
- A tie to SSG1's printed quantity `hedgehog_over_x0` if the map involves it.
- `#print axioms` to `fpc1_a3_axioms.out`: only propext, Classical.choice, Quot.sound; sorryAx = NOT PROVED.
- One false twin under `mutate/` (the map with a squared factor in place of the factor) that must fail to compile.
- No `sorry`, `axiom`, `native_decide`; never `import ChainCert` or bare `import Mathlib`.

## Outputs

`RESOLUTION_SSG1_A3.md` (under 80 lines, with one of the three words); short appended "Addendum A3" sections in
`CHAIN.md` and `DEPARTURES.md`. Whether any graded number on the record used the wrong expression: named, or "none
found" with where it was looked for.
