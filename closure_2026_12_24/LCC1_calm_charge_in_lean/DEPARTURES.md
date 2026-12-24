# LCC1 departures

The frozen page and [LCC1_Statement.lean](LCC1_Statement.lean) (commit 8056723fb0) stand unchanged. Nothing asked for was left out.

- **D1. Added, not asked for:** [lcc1_match.py](lcc1_match.py) holds the frozen rules for the push and the meetings against the theory's own programs (RFM3's `push`, GWP14's `meet`). It was written after the proofs. It guards against proving things about the wrong rules.
- **D2. Added, not asked for:** [LCC1_MUTATE.lean](LCC1_MUTATE.lean) offers Lean the true proofs for altered statements, and one proof with a hole. Lean refuses six and flags the hole.
- **D3. How the altered statements were written.** F1 leaves eps out of the first of T4's two equations. F2 is refuted with a pull of half the edge. F4 asks only that some touch without warmth exists. F5 keeps T9's rule and puts the pair's own direction in place of the clock's.
