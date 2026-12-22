# FEX5: the field of an isolated body is smooth, with no cited theorem (frozen before any proof)

What is open: FEX4 left row S2b of the derivation spine with one named statement, `FEX4.InteriorC1 K`: every weak solution of the law's equation with continuous matter of compact support has a C^1 potential on every ball.
Target 1: `FEX4.InteriorC1 K`, word for word, for every K. Target 2: `FEX4.OneSmoothField K`, for every K, with no premise.
The parts are the statements in FEX5_Statement.lean; the proof on paper is PROOF.md. The parts may be changed if one turns out false or useless (each change goes to DEPARTURES.md); the two targets may not.

Before the freeze three numbers were looked at (scratch programs, not evidence): the two inequalities of L1 on 400,000 random matrices (0.8000 against 4/5; slack 0 to 7e-10, never negative), the sphere's constant (2.00 against the 1.384 needed),
and the flux inequality on 3,000 random fields (largest ratio 0.52 against 0.85). No proof was started.

Words
- PROVED: both targets compile from source with axioms propext, Classical.choice, Quot.sound only, no sorry, no new axiom, no `native_decide`; the altered statements are refused; a reader who did not write the proofs recompiles them and agrees that the statements say what RESULT.md says.
- PART: some parts proved, a target missing. The missing part is named exactly.
- FAILED: a part is false in a way that cannot be mended.

Not claimed whatever happens: any gate, any value of kappa, any other row of the spine, that the law is right. The word in the spine is DRV1's to change.
Prior work: interior C^1,alpha regularity for equations of this kind is classical (Ural'tseva, Uhlenbeck, Tolksdorf, DiBenedetto, Lewis, Evans, Lieberman) and the use of a small spread of stiffness goes back to Cordes. What is new, if it works, is a proof checked in Lean.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
