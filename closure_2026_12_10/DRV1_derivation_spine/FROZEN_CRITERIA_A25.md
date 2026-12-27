# DRV1 addendum A25: frozen criteria (row S2b graded again: the action's own field on all of space)

2026-12-27. Written and committed alone, before any proof, check or edit of A25. Carl asked for the grading; the word
follows from A9's rules and this file, not from a decision. Information only: adopts nothing, changes no gate word.
kappa = 1/2, X = 5.41 and L* stay FITTED; footings never pooled. The criteria of A9 to A24 are frozen and not edited. No
new word.

## 0. Input

- `FEX1_SPINE_PATCH.md`, `FEX5_SPINE_PATCH.md`, `FEX6_SPINE_PATCH.md` in `closure_2026_12_22/` (lanes FEX1 to FEX4, FEX5,
  FEX6; results 53869e3ff5, e728389dcf, bbc3c6f616, origin).
- Read before this freeze: the three patches, the lanes' result pages, their Lean statements, ELV1's and SOB1's statements,
  A9 to A24's texts on this row, and the matter models in the programs of the graded galaxy rows. **So this is not blind:
  the lanes report PROVED, and PROVED is the expected outcome, provided the missing link of section 1 can be proved.**
- A working copy of the lanes' modules was being compiled while this was written, only to type-check
  `drv1_a25_statement.lean`. The check V1 compiles everything again after this commit.

## 1. What reading found: a link is missing

Row S2b says that the field equation is the action's Euler-Lagrange equation. Its word is OPEN because existence in all of
space, uniqueness and a C^1 potential were missing. The three lanes prove those for the law's EQUATION. None of them
mentions the ACTION. The spine's tie between the two (`ELV1.D3.formB_weakU_iff`) is for one bounded region, for a density
that is continuous on its closure, and it takes the C^1 potential as given. So "the action has a state of rest on all of
space, and one only" is written nowhere, and putting the two together was left to the reader. A25 has to prove it.

`drv1_a25_statement.lean`, committed with this file and not changed after it:

- **J1 `RestIsEquation`** (the row's own words, on all of space). For matter that is measurable, bounded and zero outside
  some ball, a C^1 potential is at rest for the action on every bounded open region if and only if it solves
  div(mu(abs(g)/a0) g) = 4 pi G rho against every smooth test function.
- **J2 `OneStateOfRest`** (what the row lacked). If that matter is nowhere negative, the action has a state of rest on all
  of space with a C^1 potential and nothing else pulling from far away, and only one, up to a constant in the potential.
- **J3 `RoundIsRowS4`** (the tie to row S4). For smooth matter round about the origin, that state's pull is
  nu(g_N/a0) g_N along the radius at every point but the centre.
- **T1 `WrongSign`, T2 `OneWithoutAlone`**: two altered statements, which must be proved FALSE.

## 2. Checks (DRV1's own script; low priority, few files at a time)

- **V0 (record).** Every file of the three lanes and the eleven modules of `astra_63_push/gravity` they stand on equals
  origin byte for byte. The six statement files equal the copies committed before the proofs (origin 8fa2d4804c, e485e8f690,
  c5fe97d120, 92f88a8067, 3f40d6281e, ddda218ca3). The library modules used are built from their present sources.
  `drv1_a25_statement.lean` equals the copy committed with this file.
- **V1 (build).** All modules of the three lanes and the eleven gravity modules compiled from source into an empty folder,
  each exit 0 and no `error` line.
- **V2 (axioms).** `#print axioms` on every theorem that the new row text cites. Each within [propext, Classical.choice,
  Quot.sound].
- **V3 (no sorry).** No `sorry`, `admit`, `axiom`, `native_decide` in the code of any of these files, comments left out.
- **V4 (altered statements).** The lanes' three MUTATE files are refused with four type mismatches each and no other error.
  A25's own MUTATE file (three altered statements given the true proofs) is refused with three.
- **V5 (the link).** J1, J2 and J3 proved as frozen; T1 and T2 proved false.
- **V6 (use).** Every line of the spine's tables that cites S2b or a theorem of `ELV1.D3` is listed by script, and each use
  is compared with the scope of section 4. For the galaxy rows that rest on it (SPARC, HUD, AGC 114905, Milky Way) the
  matter model is evaluated down to 1e-6 kpc from the centre: it must stay bounded (at most 1.01 times its value at
  1e-4 kpc) and nowhere negative.
- **V7 (a reader).** One reader who wrote none of it reads the statement file and the new row text, states J1 and J2 again
  in their own words and definitions, and tries to break them. What the reader finds is recorded.

**Apply rule.** The word becomes PROVED iff V0 to V5 pass, V6 finds no use outside the scope, and no error found in V7
stands. Otherwise the row stays OPEN and its text is narrowed to what is proved. A check that fails or cannot run is a
departure.

## 3. Reading: what the row still lacked, item by item

| from | item | counts as met iff |
|---|---|---|
| A22, 1 to 6 | function space, harmonics, Browder-Minty, box bound, glue, Rellich: two roads to existence | existence itself is proved by any road, with no cited theorem (J2) |
| A22, 7 | fall-off K/r and K/r^3, so that the solution lies in SOB1's class `InClass` | uniqueness is proved in a class that holds the solution and whose condition has a plain meaning (J2: finite energy against a round lump of the same mass). `InClass` is not reached, and the row says so |
| A22, 8 | C^1, by Lieberman's theorem | C^1 is proved on all of space with no cited theorem (J2) |
| final table | "domains other than boxes (R^3 included)" | R^3 by J2 |
| final table | "on boxes, Lieberman's theorem itself" | not proved; judgement (i) |
| A2 | "phi assumed C^2 (C^1 for the weak form)" | J2 gives C^1; judgement (ii) for C^2 |

## 4. Judgements made here, before the checks, so that they can be challenged

- **(i) Boxes.** The theory's field lives in all of space. Boxes came in as a road to it and for the disc solver. No step
  that cites S2b needs a C^1 potential on a box: the disc row S10c-disc works in the mean square. C^1 on boxes therefore
  does not decide this row. It is printed as not proved without Lieberman's theorem.
- **(ii) The equation is meant against test functions.** At every point it holds where the potential is C^2 and the matter
  continuous (`ELV1.D3.formB_stationaryU_iff`). It cannot hold at every point for a body with an edge, and a C^2 potential
  is not to be had in general (`FEX5.Sh.no_C2_potential`). The graded numbers solve the integrated form.
- **(iii) Matter.** Bounded, nowhere negative, zero outside some ball. The programs of the graded galaxies put matter only
  inside their cylinder. Not covered: matter without an end, point masses, infinitely thin discs. Round models of those
  kinds go through the spherical rows (S2c, S4), which have their own theorems.
- **(iv) Alone.** That nothing else pulls from far away is a condition on the state looked for, so it is part of the scope
  and not a postulate; T2 shows that it is needed. No step of the spine puts a galaxy into an outside pull.
- **(v) The action** is form B's static functional, postulate P1. That P1 is chosen and not derived stays as it is, and so
  does everything that moves in time. The action on record since 26 December is another one, with lanes of its own; this row
  says nothing about it.

## 5. Counts

If PROVED: PROVED 28, PROVED-DISCRETE 0, COMPLETE-WITH-NUMERICS 1 (S13d), POSTULATE 2 (P14, P16), FITTED 1, OPEN 2 (S12d,
S14b), 34 rows; with S18, 35 rows, OPEN 3. **SPINE CLOSED: NO. SPINE COMPLETE: NO.** No gate word moves. Otherwise the
counts stay as they are.

## 6. Where the text goes

`SPINE.md`: the row in the final table and a pointer in section 1's row, one line under the counts, point (6) of row
S10c-disc where it names S2b's word, and a section A25 at the end. `RESULT.md`: title and one paragraph. `POSTULATES.md`: the
P2 line (whole space) and the scope above. `DEPARTURES.md`: a section A25. The three patches: one dated line each. Dated
texts of A1 to A24 are not edited. The proofs stay in this folder and in the lanes' folders, not in the `lean_2026` library.
