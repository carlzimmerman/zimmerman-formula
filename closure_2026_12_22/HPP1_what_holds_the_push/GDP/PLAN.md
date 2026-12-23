# GDP plan

The frozen text is `../ADDENDUM_A1.md`. Written here before the full set was looked at (three single boxes of 500 pieces had been seen while testing: at 0.1 a0 they gave 0.102, 0.087 and 0.073 against form B's 0.091).
- `gdp.c`: units G = n = d = 1, a0 = 4 pi. Ewald sums, conducting boundary: the mean total pull is given, b = g - 4 pi P.
- Cooling for the settled case: 40 heats from 12.6 to 0.03 in units G n d^2, 40 rounds each, then a stop until nothing moves by more than 1e-6.
- Main set: 21 boxes of 500 pieces, all three histories. Second size: 6 boxes of 1000 pieces, settled and dropped.
- Then: 4 times slower cooling, and the electric sign as the altered copy.
- `gdp.py` reads the outputs and applies the frozen table. Errors from the scatter between boxes.
