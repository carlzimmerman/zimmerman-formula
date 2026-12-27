# GRD1: text offered to the derivation spine (the word is DRV1's and Carl's to change; nothing is applied here)

> **Applied on 27 December 2026** in the spine's addendum A24, on Carl's decision: row S10c-disc is PROVED. The row's text there is the one that counts. It names seven points outside the theorem: the four below, the single midplane values, the finite walls, and one more found while grading (the Newtonian field in the graded shift).

Row **S10c-disc**, now PROVED-DISCRETE. Its residual reads: "the continuum limit (Gamma-convergence of the lattice energy to AQUAL) ... the continuum target on boxes is `SOB1.Box.aqual_existsUnique`; Gamma-convergence of a variational
lattice to it is not proved (SOB1 T11 not attempted)".

Offered in its place:

> | S10c-disc | **PROVED** (GRD1) | ... , GRD1 | the continuum limit is proved in Lean for the graded solver's own lattice (`GRD1.solverGoesToLaw`, `GRD1.gammaToLaw`, `GRD1.solver_as_run`), as a solution in space
> (`GRD1.solutionInSpace`), and for cube lattices on SOB1's boxes in every dimension (`GRD1.boxLatticeGoesToLaw`, to `SOB1.Box.aqual_existsUnique`'s minimiser). Scope: fixed outer walls with C^1 wall values; density bounded and continuous
> almost everywhere (or square integrable); cells to 0 and neighbouring cells to equal width; convergence of the energy, of the potential and of the field in mean square, not of single midplane values, and no rate. |

What this does to the counts, if applied: PROVED 26 -> 27, PROVED-DISCRETE 1 -> 0. The rows S2b, S12d, S14b, S18 and S13d (P17) are not touched. **SPINE COMPLETE stays NO** as long as any of them is open.

Not covered by the theorem, and to be said in the row (independent reader, 27 December 2026): in the program the outer wall sits on the first cell edge beyond a set distance and so moves a little with the grid; the wall values are joined
by straight pieces and use the summed cell masses; the weights of the SPARC gas rings are fitted again on each grid; and the program stops on a test of the gradient, which 33 of the 954 graded solves missed.

Remark for the row's text: the modules are files of this lane, not of the `fable_independent_2026/lean_2026` library; `build.sh` compiles them from source on top of its built modules DRV1, ELV1 and SOB1.
