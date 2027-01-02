# GTR1 addendum 1, committed alone before the program is changed or run again

1 January 2027. **Information only; adopts nothing; moves no gate word.**

The first full run ([output](gtr1_first_run.out)) is NOT EVALUABLE on both pulls. Two checks fail, and each points at a fault in the program, not in the physics asked about:

- **K4 fails on P1** (no winds, no cooling, and no hot gas at all inside the virial radius). Departure 1's drop-out took every zone inside the virial radius that was colder than 3e4 K. In-falling gas that has not yet reached the accretion shock is cold because it was never heated, not because it cooled, and it went to the galaxy before it could shock. So no hot halo could form in any run, and the galaxy ended with up to 83e9 Msun of cold gas (the Milky Way has 12e9).
- **S1 fails on P2** (eps = 0 keeps 0.39 inside), and gas ends at 1e30 kpc. The law was applied to the ordinary matter inside every radius, including the Hubble flow at z = 50. By CPT1's D2 the loose field below the threshold feels gravity alone, so the law's pull belongs to the bound body, not to the expanding background.

## The two changes (nothing else changes: inputs, grid, words, lines, rows, checks)

1. **Drop-out only for gas that has been heated and cooled again.** Each zone keeps the highest temperature it has had. A zone inside the virial radius goes to the galaxy only if it has once been above 1e5 K and is now below 3e4 K. Never-heated gas falls by hydrodynamics until it shocks or reaches the galaxy's wall.
2. **P2's law acts only inside the virial radius.** For gas at r at most R_vir(t), the pull is the stronger of Newton and the law on the ordinary matter inside r. Outside it, and at every radius before the first shell collapses, the pull is Newton. P1 is unchanged.

The words, lines and rows are those of the page. The first run stays in the record. Expectations are not changed.

GTR1 addendum 1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
