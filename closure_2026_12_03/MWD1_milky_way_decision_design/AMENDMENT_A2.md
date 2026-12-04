# MWD1 AMENDMENT A2: gate G1 without a cut on the parallax it compares (owner, 2026-12-04: "Amend G1 (A2)")

Committed alone on 2026-12-04, about 12:20 UTC, on the owner's choice in the MWD1 session
(`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-04b_MWD1_AMEND_G1.md`).
- **Status at commit:** no DR4 velocity of design B's sample has been read, and `--curve` has never run.
- **Scope:** this amends FROZEN_CRITERIA.md (sha256 44fc61c4...afaf) section 6, G1 only. Section 6's G2 as amended
  by A1 (sha256 2865f411...534f), and everything else, are unchanged.
- **Not hidden:** G1 as frozen (FAIL, 1.0382) is printed first beside every word.

kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Self-built only; not blind to SB1's curve; the
expected word stays LEVEL (preference chance about 0.14-0.18). Adopts nothing.

## Disclosure

A2 is written **after** its numbers were seen (DEPARTURES D5, `run/g1_info.out`). Those numbers pass: overall 1.0007,
and 0.982-1.013 in every Zhang-parallax bin from 0.1 to 5 mas. It is written **before** any velocity.
- A1 was written before its gate had run on design B's sample; A2 was not, so A2 carries less weight than A1.
- What it answers is a defect of construction, the same kind as D1. The frozen G1 selects on the very DR4 parallax it
  compares, so where the parallax is small it keeps the stars that scattered high. At Zhang parallax 0.1-0.2 mas only
  24.8 % of stars pass that cut, and the cut set reads 1.101 there.

## The amended gate G1' (replaces section 6's G1 for the word; the frozen G1 is still printed)

- **A2.1 Stars.** The cross-matched giants of section 3 items 1-3, before any disc cut and before any velocity, with a
  finite corrected parallax (DR4 parallax minus `tentative_parallax_bias`, the sign as frozen) and a finite
  parallax_error. **No cut is made on the DR4 parallax or its S/N.**
- **A2.2 Overall.** The median over these stars of (corrected parallax x d), with d = 1 / w_Z, must lie in
  [0.97, 1.03], the frozen window.
- **A2.3 Per bin.** The same median in each Zhang-parallax bin with at least 100 stars must also lie in [0.97, 1.03].
  - Bin edges in mas: 0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.5, 5.0, infinity.
  - The bins [0, 0.1) and [5, infinity) were not looked at in D5. They are included, which makes the gate stricter,
    not looser.
- **A2.4 Not evaluable.** With fewer than 100 stars overall, G1' reads NOT EVALUABLE.
- **A2.5 FAIL or NOT EVALUABLE:** NO VERDICT (DISTANCE SCALE), with the as-computed word printed after it.
- **A2.6 Printing.** G1 as frozen runs as before and is printed first. Every word line reads: "G1 as frozen: <word>;
  G1' (Amendment A2): <word>". It sits beside A1's "G2 as frozen: <word>; G2' (Amendment A1): <word>".
- **Stated, as for the frozen G1:** Zhang's parallax uses the DR3 parallax as a measurement, so the gate is partly
  circular. It checks the scale, not independence.

## Order

This file is committed alone. Then G1' is coded and run, and the run's output is committed. `--curve` runs only after
G2' (A1) has also been written on design B's positions.
