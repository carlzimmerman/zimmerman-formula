# GRD1: what changed after the freeze (e466641c3f)

**D1. A sentence of the frozen criteria is wrong.** Under "One condition of target 1" the criteria say that a grid with widths 1 : 3 : 1 : 3 "keeps an error of 8e-4 that does not shrink". That error was made by the test, not by the grid:
it integrated with 8 points per piece. With 32 points the same error falls fourfold per halving (2.7e-4, 6.8e-5, 1.8e-5), and a 1 : 3 grid goes to the law. The reason given there (the slopes along a face carry the weight of the neighbours'
widths) is true but not enough: on a 1 : 3 pattern these weights still add up right.
What stands, on new evidence (grd1_twin.py, written after the freeze): the condition cannot simply be dropped. On a repeating pattern 1 : 1 : 3 a ripple lowers the lattice's energy density to 0.984 to 0.986 of the law's
(exact small problem, `grd1_twin_cell.out`), and the lattice's own least energy stays about 1 per cent off however fine the grid (`grd1_twin_flat.out`, `grd1_twin_sloping.out`). So the condition is sufficient, not necessary, and without any
condition target 1 is false. The four targets are unchanged.

**D2. Densities with jumps, added before their proofs.** The frozen targets ask for a continuous density. The graded SPARC rows have rings of gas and shells of bulge light, whose density jumps. `GRD1_Statement2.lean` therefore
states targets 1, 1b and 2 again for every density that is square integrable over the cylinder, with cell masses that are right in the mean square, and says when the solver's own cell masses (3 x 3 Gauss points) are good enough: for a
continuous density in the frozen sense, for a bounded density that is continuous at almost every point in the mean-square sense. The frozen targets are derived from these. Nothing was taken away.

**D3. Part W** is proved in the wider form `WeightsL2` first; the frozen part `Weights` follows from it but the join does not use it.

**D4. Altered statement M4** is refuted twice: as frozen (`M4`, only the law's energy has the other sign; then the law's side contradicts itself) and in a form that is sound by itself (`M4b`, energy and equation both have the other sign).
M2 is refuted in Lean too, which the criteria did not ask for.

**D5. Finished five days later, 27 December.** The computer restarted on 22 December at 19:58 EST, minutes after the last file was written, and nobody went on. The box theorem, the altered statements and the build script had been written but not committed, and the result page had four empty slots. On 27 December everything was
compiled again from source, the slots were filled and one reader compared the page with the code. No Lean file was changed. Corrected on the page because it said more than is proved: "exactly one solution" (proved: one least-energy state, which solves the weak equation); "for the program as it runs" (its wall, wall values, refitted SPARC gas weights
and stopping test are not covered); "are the law's, up to the fineness of the grid"; the symmetry and smoothness the theorem asks for; what is proved on boxes; where the outer wall sits; what the 81 per cent and the refused texts show; which disc numbers are meant. And one sentence of D1 above says too much: "without any condition target 1 is false" rests on numbers, not on a proof.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
