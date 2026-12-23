# OPR1: STOPPED BEFORE IT WAS FINISHED. One published theorem, as written here in Lean, implies the smoothness that spine row S2b lacks. The theorem itself is not proved, and its wording was not checked a second time

2026-12-22. Information only: adopts nothing, moves no gate word and no word of the derivation spine. kappa = 1/2, 5.41 and L* are FITTED. Every statement is for all a0 > 0, so for both footings alike.
**Corrected 2026-12-22:** this page said that criteria and statements were committed alone first, and that the statement file is unchanged since. Neither can be shown. `FROZEN_CRITERIA.md` was written at 17:29 by its file time, was never committed until this correction, and is unfinished: its last section, "The statements", is empty, and the checksum it announces is not in it. `OPR1_Statement.lean` entered git in the lane's only earlier commit (4840fd8c44, 17:45), together with the proofs. **So nothing in this lane counts as frozen beforehand.** The two compiled proofs do not depend on that. Checksum of `OPR1_Statement.lean` as committed: sha256 43645820b5d1...

**Why it stopped.** Another session is proving the smoothness itself (lane FEX5, `closure_2026_12_22/FEX5_field_smooth`). If that lands, no outside theorem is needed and this page is only a record. If it does not, this is the fallback.

## What stands

Compiled once from source by the lead after the stop, with FEX1's files built fresh: exit 0, axioms propext, Classical.choice, Quot.sound; no sorry.

| target | says | state |
|---|---|---|
| T1 `OPR1.interiorFromAntonini` | the Prop `Antonini11` implies `FEX4.InteriorC1 K` for every coefficient choice K | **PROVED** |
| T5 `OPR1.witnessAntonini` | its hypotheses are met by a field that is not zero (a round lump of mass 1) | **PROVED** |
| T2 | hence exactly one continuous field for every isolated body | follows on paper from T1 and FEX4's `smoothFromOneTheorem`; not written out in Lean |
| T3, T4, T6 | the second road, through Lieberman 1991 | NOT DONE |
| T7, T8 | the twins: with the lower ellipticity constant allowed to be zero the statements are false | **NOT DONE** |

By its own criteria the lane is therefore NOT DONE (T2 and T7 are missing).

`Antonini11` stands for C. A. Antonini, Nonlinear Analysis (2026), doi 10.1016/j.na.2026.114266, Theorem 1.1, read as arXiv:2601.07140v3. It needs no bound on the solution, which Lieberman's theorem does.

## Weak points

- **Whether `Antonini11` says what the paper says was not checked by a second reader.** If the Lean wording were stronger than the paper, T1 would prove less than it seems. This check comes first if the fallback is ever used.
- The paper's proof was not checked, and the journal version was not opened. Lieberman's original was not read.
- No altered twin was run, so nothing here shows that the hypotheses bite.
- Whether S2b may read PROVED MODULO NAMED CLASSICAL THEOREM on this basis is for the spine's owner lane. A theorem from 2026 may not count as classical.

Termination line: OPR1; stopped; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED.
