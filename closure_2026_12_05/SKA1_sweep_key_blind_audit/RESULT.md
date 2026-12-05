# SKA1 result: the SKM2 sweep key fails its blind audit

Criteria `FROZEN_CRITERIA.md` (committed alone, local 4e49acbc25). Part B structure and the prediction script were
committed before any flag or dispersion (local bb6da4c593). Blind flags and predictions were committed before any
dispersion was fetched (`predictions.json`). kappa = 1/2 and 5.41 FITTED. Footings never pooled. CQ2 UNDECIDED. Adopts
nothing. No line here says the data confirm, support or rule out a theory.

## Word: AUDIT FAILS (canonical and alt), by the frozen rule "the in-sample check fails". Gates K1, K2 pass; K3 (predictions before dispersions) holds; no dispersion was fetched (D1).

**Part A, the in-sample check with blind flags: IN-SAMPLE FAILS on both footings.**
- **The flagger.** An independent Opus agent classified 149 shuffled names from the imaging literature only. It was
  given no residuals, labels, dispersions or hypothesis, and returned 29 systems with T = 1.
- **What the blind flags do to K\*.**
  - **DF2 is not swept.** Blind T = 0: Montes+2021 and Golini+2024 explicitly find no tidal feature, down to
    mu_g = 30.9 mag/arcsec^2. SKM2 had counted Keim+2022's contested distortion.
  - **UGC06923 is wrongly swept.** It is a SPARC group member labelled KEEP. Blind T = 1: an optical warp attributed to
    NGC 3992 (astro-ph/9608124). Its gpar is above 0.005.
  - NGC 147 and DF4 are still swept, as before.
- **Flags that changed against SKM2's** (labelled systems): Antlia II, Bootes II, Crater II, Grus I, Ursa Major I,
  J130028.34+274820.5, DF2, UGC06923.

So the key needed exactly the flag the blind protocol does not give (DF2), and it also catches a SPARC galaxy that
keeps its boost.

**Part B, out of sample (predictions committed; no grading).**
- 29 hosted dwarfs outside SKM2's sample were collected with dispersion references only: Virgo, Hydra I and Perseus
  UDGs, NGC 5846-UDG1, KK 197 and M32. Two were excluded for a missing required field (PUDG R21 has no host distance;
  UDG1137+16 has no host speed).
- K\* predicts SWEPT for **M32 only** (blind T = 1, gpar 0.19). Every other system is predicted KEPT, which is what the
  plain all-KEPT baseline already predicts.
- For M32 the two states predict 55.9 and 57.1 km/s (canonical), 2 % apart. M32 sits in M31's strong field, so the law
  is nearly Newtonian there, and M32 cannot be decisive at any measured error.

## D1 (departure, stated with its reason; made after the Part A word and the predictions, before any dispersion)

The criteria call for a third agent to fetch the 27 dispersions and grade them. That step was not run, for three
reasons.
- **The word is already fixed.** It is AUDIT FAILS by the frozen rule, because the in-sample check failed. No
  out-of-sample outcome can change it.
- **The key adds nothing out of sample.** Only one system is predicted SWEPT, and it cannot be decisive. The rest
  would grade only the all-KEPT baseline (the record's existing static form on cluster UDGs). That is a question of its
  own, not this key's.
- **The predictions stay committed.** If that question is wanted, the predictions in `predictions.json` are on
  record, and a fetch can be run against them later under its own criteria.

## Reading

SKM2's candidate ("tidally disturbed AND gpar > 0.005") does not survive blinding. It rested on DF2's contested tidal
flag, which a blind reader of the imaging literature sets to 0. With blind flags it also sweeps UGC06923, a SPARC
galaxy that keeps its boost. Out of sample it says almost nothing: in clusters gpar is tiny and the key predicts the
same as the existing form, and its one swept prediction (M32) lies where the two states coincide. **The key is closed
as a mutation.** What separates DF2 and DF4 from the boosted dwarfs remains open. Neither size, mass, host field
(SKM1) nor a blind tidal flag (SKA1) does it.

## Files

`FROZEN_CRITERIA.md`, `partB_structure.jsonl`, `blind_flags.json`, `ska1_predict.py`, `ska1_predict.out`,
`predictions.json`.
