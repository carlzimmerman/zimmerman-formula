# SYN20 departures and additions

- **D1.** The one-body check first used a ball of width 0.1 at distance 1 and missed its line (1.013). That is the ball's own size, not an error: width 0.03 gives 1.0015, width 0.01 gives 1.00014. The check now uses 0.01. No row changed.
- **D2.** P9's "smooth matter around it" was not spelled out in the rules. Used: the lightest census row's column at the cloud's distance from the centre, as two Gaussian layers (gas, stars) with the same mass and mean square height; clouds in the middle plane; no neighbouring clouds.
  Subsets b, c and d fell under 100 clouds (72, 0, 0) and were left out by the rules, so the error is the counting error alone.
- **D3.** P8 adds a cloud of 1e6 Msun and 50 pc right around the Sun, which the rules did not ask for. It is the largest part and still 400 times under the line.
- **D4, after the frozen rows, decides nothing.** `syn20_after.py`: SHO39's judge set by set, with its robustness versions and power 0. `syn20_gate_with_cut.out`: G10a with the clusters' cut switched on. `syn20_core.out`: what a cut does to the inner slope of a small galaxy.
- **D5.** `syn20_discs.py` got two switches after its first run (a size cut and a tag for the output's name). Without them it is the program that was committed before the data.
- **D6.** The blind repeat pointed out that the energy has no ordinary slope where the blurred matter has a whole ring of equal maxima: the smallest speck turns the ring into one peak. The rules set such rings to zero, and so does the repeat. In the graded discs this happens only where the centre is hollow at that size.
