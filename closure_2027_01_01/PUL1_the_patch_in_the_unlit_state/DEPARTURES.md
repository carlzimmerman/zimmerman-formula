# PUL1 departures from the page (b02d7f4a60), each written before the rerun it covers

1. **The first sabotage run did not run the sabotage, by a fault of my program.** `pul1.py` read its `sab` flag after running pam1.py's own code, and pam1.py's stage 1 sets `sys.argv = ["mtl1.py"]`, so the flag was lost: the "sabotage" run was the main run again (same numbers, X 33.2, same words) and wrote over `pul1.out` and `pul1.json` with identical contents. **Repair:** the flag is read before pam1.py's code is run. Nothing else changes. The main run's numbers and words are as first printed (the overwrite was identical); the sabotage is rerun.

PUL1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
