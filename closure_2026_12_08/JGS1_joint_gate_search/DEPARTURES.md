# JGS1 departures from JGS1_CRITERIA.md

Written after the run and committed with the result. None changes a word.

- **D1 (the screen table "written in full").** The full per-member screen file (`jgs1_screen_members.csv.gz`,
  262,572 rows, 1.4 MB) is written by `jgs1.py grade`, but the repository ignores `*.csv.gz`, so it stays local. It is
  regenerated in about 5 s from the committed outputs. What is committed instead:
  - `jgs1_length_classes.csv`: each class's words and numbers at every length and T*;
  - `jgs1_screen_groups.csv`: the 28 distinct screen-word groups, with their members' parameter values;
  - the class-assignment rule (criteria section 2a; `assign()` in `jgs1.py`).

  Together these fix every member's words exactly.
- **D2 (MUTATE scope).** The reversed-step twin was run at form B's 25 pc as frozen. The bare point L = 0 was also run
  as a control row. That row carries no word.
- **D3 (G2 grid density beside the slice).** The criteria warned that the length grid's 15 % step might miss a narrow
  G2 slice. The word does not depend on the slice. G2's registered reading fails on the seven-bin chi2 line at every
  graded length and T*. The lowest values are 20.50 (step) and 19.85 (tidal) on canonical, and 23.42 and 23.03 on alt,
  against a line of 14.07. In every stretch between grid points where the pooled gamma enters the band, the bins
  chi2 stays at least 21.5 on both sides. This is stated, not re-run.
