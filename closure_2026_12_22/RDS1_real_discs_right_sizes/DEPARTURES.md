# RDS1: where the run departs from FROZEN_CRITERIA.md

Written before the real fit was opened.

1. **Errors widened** by the ratio the 400 new mocks give (`rds1_widen.out`), as addendum A1 says.
2. **"What the halo can hold"** is computed with inner slope 0.5 for both slopes, as SYN14's fit does.
3. **Second live halo:** our rigid bend times the ratio live over rigid of SYN14's blind repeat, as in `syn14_compare_live.py`.
4. **`rds1_endtoend.py`, first version wrong.** It scaled a disc's error by its median pull, which is zero for a few discs with hardly any neighbours; the errors came out up to 200,000 times too large. Seen because the plain slope printed 0.00 everywhere. Its four outputs were thrown away and the runs made again with the mean pull. It sets no word.
5. **The blind program is not fully blind:** its writer had seen one-line summaries of SDA1 and SYN14 before starting (`blind/BLIND.md`). It reported before our real fit was opened, and its result (no bend; live A -0.05 +- 0.05) was read then. The rules were frozen before that.
