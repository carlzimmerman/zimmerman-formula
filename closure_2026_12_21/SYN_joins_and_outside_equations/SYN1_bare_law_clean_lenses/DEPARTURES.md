# SYN1 DEPARTURES

- **D1 (after the controls, before any graded number).** The control "external field 0 returns LAW" had a line of 1e-6 in the script (none is given in
  CANDIDATES). It read 7e-6, because NWT7 uses 3.08568e22 m for a megaparsec and EFG1's side 3.0857e22. Line set to 1e-4 and the build rerun.
- **D2 (after the graded run).** The frozen MUTATE (law's part x 0.5) **did not do what it had to**: the word on (c) was already WORSE, the bottom of the
  scale, so it could not change, and that run exits 0. It moved the word on (b) from NO BETTER to WORSE. A second mutant was added:
  `--plant` puts the law's own curve in place of Li et al.'s data. It turns the word on (c) to FITS on both footings and exits 1. The graded output is byte for byte
  the same after this edit.
- **D3 (after the graded run).** `syn1_check.py` was added: the deciding number by a closed formula, without any harness.
- **D4.** Extra rows beyond CANDIDATES: words of the uncapped-cold row in the mass variants, and the leak without its error for all models.
