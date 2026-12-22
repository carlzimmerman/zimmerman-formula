# RDS1: where the run departs from FROZEN_CRITERIA.md

Written before the real fit was opened.

1. **Errors widened** by the ratio the 400 new mocks give (`rds1_widen.out`), as addendum A1 says.
2. **"What the halo can hold"** is computed with inner slope 0.5 for both slopes, as SYN14's fit does.
3. **Second live halo:** our rigid bend times the ratio live over rigid of SYN14's blind repeat, as in `syn14_compare_live.py`.
4. **`rds1_endtoend.py`, first version wrong.** It scaled a disc's error by its median pull, which is zero for a few discs with hardly any neighbours; the errors came out up to 200,000 times too large. Seen because the plain slope printed 0.00 everywhere. Its four outputs were thrown away and the runs made again with the mean pull. It sets no word.
5. **The blind program is not fully blind:** its writer had seen one-line summaries of SDA1 and SYN14 before starting (`blind/BLIND.md`). It reported before our real fit was opened, and its result (no bend; live A -0.05 +- 0.05) was read then. The rules were frozen before that.
6. **Addendum A2: NOT USABLE** by its own rule; see addendum A3.
7. **Addendum A3, first program: its check FAILED** (`rds1_sharp2_check_first_FAIL.out`: a true bend of 1 found as 0.80 +- 0.02 in reading S; 0.85 to 1.15 was asked). No real sky had been run with it. Cause: the slope of the true pull on the table's pull was taken from skies in which the tables were the truth; but the tables' spread already holds the errors, so the true spread is smaller. It made the forecasts too strong, against the theory. Mended: true spread = (spread of the tables - errors) / slope^2. The check is run again on both live halos and both footings, and must pass before a word is used.
8. **Addendum A3, the check after the repair:** a true bend of 1 is found as 0.86, 0.85 and 0.88 (canonical live 1, canonical live 2, alt live 2); the second misses the line of 0.85 in the third decimal. The method is not tuned further. Instead the bend that the made-up skies carry is lowered by what the check still loses: the smallest (found - its error) of reading S over five checks (the three above and the c4 halo with live 2 on both footings), 0.82 or less. The least allowed bend is then about 0.45 of the forecast and not 0.55, kinder to the theory. Written before any real sky was run with this program.
