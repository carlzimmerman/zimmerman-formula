# GRD1: does the computer's grid go to the law? (frozen before any proof)

**What is open.** Every disc number of the scorecard (rows of G10, G11, G12, G16 that use the law's own field equation) comes from a lattice solver. Row S10c-disc of the derivation spine is PROVED-DISCRETE: DRV1 A8 and A10 proved that this
lattice has exactly one solution and that the code solves exactly these equations. Not proved, and named in the spine as what keeps the row from PROVED: the continuum limit, that is, that the lattice's solution goes to the solution of the law's
equation when the grid is refined (Gamma-convergence of the lattice energy to AQUAL). SOB1's target T11, the same question, was never attempted. No other lane holds it (searched in the lanes of 18 to 22 December and in the log before this file).

**Targets**, word for word as in GRD1_Statement.lean (compiled before the freeze), for every K:
1. `SolverGoesToLaw K`: the grid of the solver itself (stretched rings and layers, both families of faces, mirrored axis and plane, wall values, cell masses that may be a little wrong, a computer answer that may be a little off the minimum).
1b. `GammaToLaw K`: Gamma-convergence, both halves.
2. `SolutionInSpace K`: the limit is a solution of the law's equation in space, not only in (R, z).
3. `BoxLatticeGoesToLaw K`: the letter of the spine's residual: a variational lattice on SOB1's boxes, in every dimension, goes to `SOB1.Box.aqual_existsUnique`'s solution.
The parts (A, D, P, W, F, N, I) are in the same file. A part may be changed if it turns out false or useless; every change goes to DEPARTURES.md. The four targets may not be changed.

**One condition of target 1, chosen before any proof.** The grid must become fine in two ways: the widest cell goes to 0, and neighbouring cells become equal in width. The solver's stretched rows with growth factor 1 + q satisfy the second to q.
Without it the statement is false in general: the slopes along a face get the weight of the neighbours' widths. A numerical twin (widths 1 : 3 : 1 : 3) keeps an error of 8e-4 that does not shrink, while stretched rows that become even fall fourfold per halving.

**Looked at before the freeze** (scratch programs, not evidence): the energy as written in the Lean file equals the solver's own energy function on three of its grids with random states to 8e-16 (relative); the parts P, W, D, N, I on grids of 12 to 96 cells per
side with random, striped and smooth states (P's ratio 0.18 against the allowed 1; W's constant 0.05 or less; D's squared errors fall three- to fourfold per halving; N's constant about 3;
I goes to 0). No proof was started.

**Words**
- PROVED: all four targets compile from source with axioms propext, Classical.choice, Quot.sound only, no sorry, no new axiom, no `native_decide`; the altered statements are refused; the energy in the Lean file equals the solver's on the real grids
  of the graded rows to 1e-12; and a reader who did not write the proofs recompiles them and agrees that the statements say what RESULT.md says.
- PROVED (SOLVER): targets 1 and 1b as above, target 2 or 3 missing. PROVED (BOXES): target 3 only.
- PART: none of the targets complete; the missing part is named exactly.
- FAILED: a target is false. Then the counterexample is the result.

**Altered statements.** Each is a false variant of target 1 and must be refused by the finished proof. M1: every face carries its full volume instead of half (the energy would go to twice the law's). M2: the wall values are left out of the lattice
(0 in place of b). M3: the neighbour condition is dropped from `Fine`. M4: the mass term of the law's energy has the other sign. For M1 and M4 the lane also tries to prove in Lean that the altered statement is false.

**Not claimed whatever happens.** Any gate, any value of kappa, any other row of the spine, that the law is right, how fast the error falls with the grid, or that a single value on the midplane converges: the convergence proved is that of the energy, and of the
potential and the field in mean square over the cylinder. The word in the spine is DRV1's to change; this lane only offers a patch.

**Prior work.** Convergence of lattice schemes for equations of this kind is classical: Gamma-convergence (De Giorgi, Dal Maso, Braides), monotone operators (Browder, Minty, Leray and Lions), and the gradient discretisation method (Droniou, Eymard,
Gallouet, Guichard, Herbin), whose three properties are the parts D, I and P here. What is new, if it works, is a proof for this solver's own grid, checked in Lean.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
