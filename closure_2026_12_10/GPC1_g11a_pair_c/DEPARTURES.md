# GPC1 departures

- **D1 (memory only).** The first run (`run_main_first_attempt_killed.txt`) showed peak RSS climbing by about 0.36 GB per
  rebuilt cell (3.02 GB after 4 of 13 cells): the dropped harness namespaces were held in reference cycles. Over 13
  cells this would cross the 4 GB stop in section 4. The run was stopped by hand after the cells base, K2_sigma0,
  EDD_P and EDD_U had printed. One line was added after each cell: clear the namespace and run `gc.collect()`. No
  number, grader, cell or word changes. The re-run's printed numbers for the four cells equal the first attempt's
  (checked in RESULT.md).
- **D2 (reading of section 3, fixed before the words were read).** In section 3 (ii) "allowed choice" means the
  data-justified choices: C-AUG (if J1 and J2 hold), Eddington PRIMARY and the upper bracket. Hot gas has its own
  clause (i). The code applies this reading. Moves from hot gas are printed as information.
