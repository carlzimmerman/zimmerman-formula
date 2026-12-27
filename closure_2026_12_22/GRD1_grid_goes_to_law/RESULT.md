# GRD1 RESULT: PROVED in Lean. When the grid of the disc solver is refined, its answer goes to the answer of the law's own equation

2026-12-22. Information only: adopts nothing, moves no gate word, edits no word of the derivation spine. (Later on 27 December the spine took this up: row S10c-disc is PROVED since its addendum A24, with what is not covered written in the row.) kappa = 1/2, 5.41 and L* are FITTED. The theorems hold for every G > 0 and a0 > 0, so for both footings alike; they are never pooled.
Statements, paper proof and criteria were committed alone before any proof (e466641c3f). `DEPARTURES.md` lists what changed after that, one wrong sentence of the criteria included.

## 1. In plain words

The disc numbers graded with the law's own field equation in DRV1 A10 come from a computer that cuts space into rings and layers. It was already proved that this grid has exactly one answer and that the program solves exactly the grid's
equations. It was not proved that the grid's answer is the law's answer. That was the one gap in this step of the derivation.

**It is now closed.** Take any distribution of matter that is the same all round the axis and mirrored in the plane, with finite total square density (sharp edges and jumps allowed), inside a cylinder with fixed, continuously differentiable values on its outer wall. Then:

- The law's energy has exactly one least state there, and that state solves the law's equation in the weak sense. (That no other weak solution exists is not stated here.)
- The solver's grid has exactly one state of least energy, and as the cells shrink and neighbouring cells become equal in width, that state goes to the law's: its energy, its potential, and the field on both families of faces.
- This also holds with the program's own way of adding up the mass in a cell (3 x 3 points), for a density that is bounded and continuous at almost every point, and for any state whose energy is close enough to the least. Outer walls, wall values and density are held fixed while the grid is refined. **In the program they are not quite fixed:** the wall sits on the first cell edge beyond a set distance, the wall values are joined by straight pieces and use the summed cell masses, and the weights of the SPARC gas rings are fitted again on each grid. It also stops on a test of the gradient, not of the energy (33 of 954 graded solves missed that line, `drv1_a10_used.out`). The theorem does not cover these four points.
- The limit solves the law's equation in space, not only in the (R, z) picture the program uses.
- On boxes in every dimension, the case the spine named, the plain lattice with m cells along each side has a state of least energy, and all states of nearly least energy go to the law's in energy, potential and field (exact cell masses; wall values through an offset field).

## 2. The theorems

| theorem | says | word |
|---|---|---|
| `GRD1.solverGoesToLaw` | target 1 as frozen: existence and uniqueness of the law's least-energy state, and its weak equation; existence, uniqueness and convergence for the solver's grid | PROVED |
| `GRD1.gammaToLaw` | target 1b as frozen: Gamma-convergence, both halves | PROVED |
| `GRD1.solutionInSpace` | target 2 as frozen: the limit is a weak solution in space, tested with every C^1 function of compact support in the cylinder | PROVED |
| `GRD1.boxLatticeGoesToLaw` | target 3 as frozen: cube lattices on SOB1's boxes, every dimension, go to `SOB1.Box.aqual_existsUnique`'s minimiser | PROVED |
| `GRD1.solverGoesToLawL2`, `gammaToLawL2`, `solutionInSpaceL2` | the same for every square integrable density | PROVED |
| `GRD1.solver_as_run` | target 1 with the solver's own cell masses (3 x 3 points) and a density that is bounded and continuous at almost every point | PROVED |
| `GRD1.m1_false`, `m2_false`, `m4_false`, `m4b_false` | the altered statements are false: full face volumes, wall values left out, source of the other sign | PROVED |

The third altered statement of the criteria, M3 (no condition on neighbouring cells), is **not** refuted in Lean; against it stand numbers only (section 3).

**Build.** `bash build.sh`, from source into an empty folder on 27 December 2026: all 39 files accepted, all five altered texts refused, no axiom beyond Lean's three ([compile.txt](compile.txt), [compile_MUTATE.txt](compile_MUTATE.txt)). A refused text shows only that it is not the statement proved; what shows that an altered statement is false is the table's last row.

## 3. Checks

- **The energy in Lean is the program's.** The formula in Lean was copied by hand into Python for this test. On the real grids of all graded disc solves of DRV1 A10 (473 grids: 12 SPARC, 455 HUD, 5 AGC 114905, 1 Milky Way; both footings use the same grids) the two agree to 2e-14 or better with random states; the line was
  1e-12. The cell masses agree to 7e-16. Doubling the weights of the R faces, on 6 grids, is off by 81 per cent (`grd1_code.out`, `grd1_code_MUTATE_M1.out`).
- **The condition on neighbouring cells.** It cannot simply be dropped: on a repeating pattern 1 : 1 : 3 the lattice can lower its energy density to 1.4 to 1.6 per cent below the law's. A pattern 1 : 3 does no harm (`grd1_twin_cell.out`, `grd1_twin_flat.out`,
  `grd1_twin_sloping.out`). These are numbers, not a Lean proof.
- **How far the graded grids are from the limit.** Three HUD galaxies and AGC 114905 were solved again on both footings with cells half as wide and half the stretch between neighbours (`grd1_refine.py`, 236,000 to 338,000 cells). The graded numbers came back the same, and the finer grid moves them by at most 1.7e-05 dex on canonical and 1.7e-05 on alt; the numbers themselves run from 0.002 to 0.039 dex in size (`grd1_refine_canonical.out`, `grd1_refine_alt.out`). It is a sample, 8 of the 954 solves. It tests the cells inside the wall, not the wall, and it does not record whether a finer solve met the program's own stop.
- **Independent reader.** One reader (an agent that had not seen the work, 27 December) compared the statements, the altered statements and this page with the solver's code. Word: *holds with corrections*. The theorems are not empty and the lattice energy is the program's; this page said more than was proved in ten places, all corrected ([DEPARTURES.md](DEPARTURES.md), D5). The reader compiled nothing and did not read the proofs line by line.

## 4. What it does not say

- Not that the law is right. It says that the lattice's energy, potential and field, in mean square and with fixed walls, go to those of the law's equation.
- **No rate.** The theorem does not say how large the error is on a given grid. That stays a matter of numbers (above, and DRV1 A10's own tests).
- **Mean square, not point by point.** The convergence proved is that of the energy and of the potential and the field in mean square over the cylinder. A single value on the midplane, which is what a rotation curve reads, is not covered by the proof.
- **The outer wall is fixed.** The solver puts it at the first cell edge beyond 300 times the graded radius (SPARC), 300 times the larger of the graded radius and three gas scale lengths (HUD, AGC 114905) or 3000 kpc (Milky Way), with a point mass's potential on it. That the answer stops depending on the wall is not proved here.
- The refinement must shrink every cell and make neighbours equal. The graded grids stretch by 4 to 5 per cent per cell; refining only the inner cells while keeping the stretch is not what the theorem is about.
- Added later on 27 December, found while the spine was graded (DRV1 A24): the graded shift of a disc is measured against nu(g_N/a0) g_N, and that Newtonian field is solved on the same grid by the ordinary linear scheme. This lane does not treat that scheme. The finer-grid runs of section 3 repeat it too.
- No gate, no value of kappa, no other row of the spine.

## 5. What was there before

Convergence of schemes for equations of this kind is classical: Gamma-convergence (De Giorgi, Dal Maso, Braides), monotone operators (Browder, Minty, Leray and Lions), the gradient discretisation method (Droniou, Eymard, Gallouet, Guichard, Herbin).
Named from memory, not re-read here. **No new mathematics is claimed.** New is a proof for this solver's own grid, with its mirrored axis, half cells at the wall and centred slopes, checked by Lean.

## 6. How to check it

`bash build.sh` compiles every file of the lane from source into an empty folder and writes `compile.txt` and `compile_MUTATE.txt`. `python3 grd1_code.py sparc|hud0|hud1|hud2|rest`, `python3 grd1_twin.py cell|flat|sloping` and
`python3 grd1_refine.py canonical|alt` repeat the numbers. The parts: A abstract limit (`GRD1_A*`), D sampling (`GRD1_D*`), P, W, F controls on the lattice, N and I the smooth function through a lattice state (`GRD1_N`, `GRD1_I*`), G cell masses
(`GRD1_G*`), J join (`GRD1_J*`), S space (`GRD1_S*`), B boxes (`GRD1_B*`), shared facts (`GRD1_Basic`, `GRD1_Basic2`, `GRD1_Hat`), the altered statements (`GRD1_Altered`), everything together (`GRD1_Main`, `GRD1_Boxes`).
