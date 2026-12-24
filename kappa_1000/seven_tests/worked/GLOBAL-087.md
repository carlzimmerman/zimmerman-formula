# GLOBAL-087, Only six ways to tile a closed world: DEAD

In such a world the true pull at a cell wall is zero, so "calm just reaches the wall" asks for a0 = 0; and if one body's pull is taken alone, all six worlds give a kappa far too large.

**The idea.** A closed world that stands still can be cut into equal regular cells in only six ways. Put one body in each cell. If its calm halo just reaches the wall, the cell's size fixes the weakest pull of the galaxy law, and only a whole number is left to choose.

**The chain** (H is the expansion rate of empty space, X = 5.41 the cold share).
1. Standing still needs matter of mean density 2 rho_DE and radius R = c/sqrt(Lambda) = c/(sqrt3 H).
2. N cells: G M = (3 pi/2) H^2 R^3/N for a cell's whole mass M.
3. Let t be the angle from the cell's centre to its wall. The body's own pull there is g = G M/(R sin t)^2 = 2.72 c H/(N sin^2 t).
4. A lone body's calm charge is used up where the pull has fallen to a0/X. So a0 = X g.

**All six worlds** ([program](GLOBAL-087.py), [output](GLOBAL-087.out); cell sizes from coordinates and from a formula):

| cells | a0/(c H) | kappa canonical | kappa alt | without the 5.41 |
|---|---|---|---|---|
| 5 | 4.71 | 13.6 | 11.3 | 2.52 |
| 8 | 3.68 | 10.7 | 8.8 | 1.97 |
| 16 | 3.68 | 10.7 | 8.8 | 1.97 |
| 24 | 2.45 | 7.1 | 5.9 | 1.31 |
| 120 | 1.28 | 3.7 | 3.1 | 0.69 |
| 600 | 1.35 | 3.9 | 3.2 | 0.72 |

The fitted 5.41 multiplies every value. Only when it is dropped do two worlds come near 1/2, and then there is no cold part and no law. To get 1/2 the share would have to be 0.20 to 0.73.

**Where the chain breaks.** Step 3 counts one body. At the point where two cells touch, the neighbour pulls just as hard the other way. The sum over all bodies is zero in all six worlds (checked by adding them up). The law of the theory needs the whole pull, and it ends at a0/X, which is above zero for any a0. So calm always ends inside the wall, whatever a0 is. Nothing is fixed.

**Other readings of "the pull at the wall"** (canonical kappa, from 5 to 600 cells)
- The body's pull less the vacuum's outward push: 6.5, 4.3, 6.1, 2.6, 0.92, 2.7.
- The mean pull over the touching sphere, evenly spread neighbours taken off: 4.4, 2.9, 5.7, 2.2, 0.84, 2.7.
- A ball with the cell's volume: 11.2, 8.9, 6.6, 5.7, 3.2, 1.8.
- A ball that reaches the cell's far corners: 9.1, 7.1, 3.6, 3.6, 2.5, **0.50**.

**About that 0.50** (0.496; alt 0.41). It is the best-looking number here, and it is chance as far as anything here shows. It is one of 30 values that run from 0.5 to 13.6, and the only one inside 0.29 to 0.83 (on alt there are three, all from 120 or 600 cells). It needs the largest world, the corner in place of the wall the row names, the fitted 5.41, and one body counted alone. The true pull at a corner is zero too. A ball out to the corners also reaches into the neighbours' cells.

**Further trouble**
- The still world does not last: a slight squeeze grows by a factor e in 0.58/H. Ours expands, is nearly flat, and has about 0.46 rho_DE of matter, not 2.
- With 5 or 8 bodies gravity at the wall is so strong (2GM/c^2 r = 0.8 and 0.6) that Newton's formula in step 3 is rough. This cannot save those worlds, whose wall pull is zero by mirror symmetry in any theory.

**What carries the row:** that one body's pull may be counted at a wall where its neighbour cancels it.
