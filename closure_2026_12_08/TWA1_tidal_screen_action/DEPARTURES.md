# TWA1 departures from the frozen criteria (origin 457b7aad5d)

All are dated 2026-12-08. All were written AFTER the derivation files d1 to d8 had printed their numbers, and BEFORE
`twa1_grade.py` existed or printed any row word. None changes a threshold, a line or a lane word.

**D1. Which G8c words pass.** The criteria say "G8 PASSES iff all four pass" but do not say which of G8c's three words
(UNBOUNDED / BOUNDED / STABLE) is a pass.
- Read here: only STABLE passes. BOUNDED is CAN1's rho0 < 0 class, which CAN1 graded as a failure.
- Effect on this lane: none. No candidate reads BOUNDED or STABLE.

**D2. G8c is read from its "iff" sentence literally; the parenthetical is checked, not assumed.**
- The frozen sentence: UNBOUNDED iff, for some direction, the coefficient is negative arbitrarily close to zero inside
  every shell. "The pole of omega^2 then reaches k -> infinity (WKB valid) ..."
- By the S'' lemma this holds for every candidate, so every G8c reads UNBOUNDED.
- The parenthetical does NOT hold, and RESULT.md prints that beside the word:
  - the coefficient's scale sqrt|alpha| is 2.6e16 / 3.1e16 m (canonical / alt), which is 420 to 490 shell widths;
  - C5's literal ghost band sits at k x (shell width) of 1e-3 to 2.5e-3;
  - near s'''s zero the band moves to k -> infinity, but the sub-shell where it exists shrinks faster than 1/k.
  - So no k of the pole or band can be resolved by a frozen-coefficient (WKB) reading.
- The words stand as frozen. A global mode analysis of the shell is named in RESULT.md as what would decide it.

**D3. C4's G8c is graded.** The criteria let C4 read NOT GRADED only for G4, G5, G9 and G14.
- G8c is graded for C4 by the same structure as C5's w(k): the screened phantom term's stiffness is S w0 + alpha_* k^2,
  and the lemma puts alpha_* through zero. It reads UNBOUNDED.

**D4. G8b for C1 and C2 is read from the Ostrogradsky residues.**
- The criteria name G8b's input for C3, C4 and C5 only.
- For C1 and C2, d4's propagator residue product is -1 (opposite signs), which is a negative-norm pole. So G8b reads GHOST.

**D5. File layout differs from the criteria's list. Content is unchanged.**
- The criteria list one file per step: keys, FRW, static limit, TT, radiation numbers, Ostrogradsky, C3 lemma and pole,
  C5, C4, MUTATE. The files are:

  | file | what it holds |
  |---|---|
  | d1 | keys |
  | d2 | FRW; `--mutate` gives the MUTATE run |
  | d3 | static limit |
  | d4 | TT and Ostrogradsky |
  | d5 | radiation, G4 and G9 numbers |
  | d6 | C5 |
  | d7 | the lemma, the C3 pole through CAN1's relation, ellipticity, the regulator |
  | d8 | C4 |

- The grader's `--mutate` reads d2's MUTATE output.
