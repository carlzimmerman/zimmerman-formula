# FXG2 departures from FROZEN_CRITERIA.md

- **D1 (stopped members).** All twelve C2 members stop at `mut1_core.evaluate`'s health stage (ii): MUT1's
  `switch_ok` requires the hi branch never to screen more than the lo branch for any test mass up to 1e11 Msun, and
  a hi-branch length growing as sqrt(M) passes 25 pc above about 4e5 Msun (RM) or at any mass whose r_e > 25 pc (RE).
  A stopped member has no card, so the frozen member word reads **BREAKS G8 (switch tightens ...)**. The per-gate
  numbers and words (G2 bins / S4 / EXT, G1, G3, G6, dwarfs' G10a, G12 / G16) are printed beside from the same
  `mut1_core` component functions the card would have called (`beside()` in `fxg2.py`), so that each gate is read
  whatever the health verdict. The lane word uses the frozen rule (a card with the ten kept and G2 passing); the
  beside numbers show that no member would have earned it on G2 alone either (every S4 and EXT is above the band on
  both footings).
- **D2 (Lean comment).** After the first Lean run the comment on `geDw` was tidied (a repeated "rounded up"); the
  main file was compiled again and `fxg2_lean.out` is from that second run (identical prints, exit 0).
- **D3 (V4K2).** V4K2's `RESULT.md` was on disk when FXG2 reported; its words are quoted, not regraded.
