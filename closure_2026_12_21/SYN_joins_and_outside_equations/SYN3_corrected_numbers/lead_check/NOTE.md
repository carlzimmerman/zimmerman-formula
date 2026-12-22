# Lead check of SYN3: the firm rows are CONFIRMED, the first-order ones were rerun but not recomputed

2026-12-21. Information only; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

| row | checked how | result |
|---|---|---|
| LIP4: NOT SEPARATED | `check3.py`, from LIP4's printed chi-squares and NWT12R's form B values, with LIP4's own word rule | CONFIRMED on both footings: -0.5, -8.3, +15.1 canonical; +10.3, +2.5, +25.9 alt. All three must reach +9 |
| MWA0's error | `check3.py`, from MWA0's own kappa error | CONFIRMED: 1.147 +- 0.104, not +- 0.0104 |
| NWT15: 12 of 17 | its own sum, with G12 waiting for data | CONFIRMED |
| `sho30.py:176` | read | CONFIRMED: with the law off, W is set to 2e-3, not 0 |
| 50 cited lines | `syn3_check.py` rerun | 50 of 50 hold the old text |
| CFF1: a zigzag function passes, a physical one does not | `syn3_cff1_full.py` rerun: same table. Not recomputed another way | FIRST ORDER, as SYN3 says |
| CLD02, CSW, LSC1 part D | not rechecked | as SYN3 says |

`check3.py MUT` (form B's old values kept) exits 1.

The README and STANDING lines that inherit old numbers stay as they are: README is on hold by Carl's decision.
