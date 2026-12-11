# FDP1 departures from FROZEN_CRITERIA.md (d8fe4b59a8)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.

- **D1 (order of commits).** `fdp1.py`'s first run stopped on a syntax error (a keyword argument named
  `max_dI_k1e-3`) before printing anything. The name was changed to `max_dI_k1em3` and the script committed (b74fb17773)
  while its second run was in progress, before any number was read. `fdp1_g11a.py` was committed before its first run
  (cc1bf79e7f); that run stopped with a NameError in the temp-dir redirect before any output, and the one-line fix was
  committed (1b4670ad37) before the run that produced the numbers. Nothing in FXG11's folder was written by either attempt
  (git status of that folder clean).
- **D2 (fdp1.json rewritten once).** A NaN check exec'd `fdp1.py`'s prefix, whose `save()` rewrote `fdp1.json` / `.out`
  with partial content. Both were restored by re-running the full script; the committed outputs are that full run
  (`run_main.txt`).
- **D3 (z 0 is infeasible, so the z 0 grades are formal).** On the consistent z rule the field at z 0 would need D =
  1.40 / 1.73 (more than all of its charge). The criteria's shell rule uses |D|, so the G-H6 grade at z 0 and the CMB
  lensing slices at z below about 0.2 are computed on a field that would carry negative cold charge. They are printed as
  computed and read as formal: the budget word is set by the infeasibility, not by those rows.
- **D4 (the borrowed FXG11 prefix writes a file).** `fxg11.py`'s prefix calls `save()`; `fdp1_g11a.py` points its
  OUTTAG at a fresh temp directory so FXG11's committed `fxg11_a2.json` is never touched (stated in the code, checked
  with git status).
- **D5 (stated, not a change).** The harness's own h (0.65) converts its k grid to h/Mpc; CFG556's h (0.6736) is used
  inside the halo model. Tinker08's parameters are held at their z 0 values at every z, and Delta_ta at 11.81 (the 5.55
  bracket is used for z_x only), as the criteria say.
- **D6 (G11a run repeated).** The first full `fdp1_g11a.py` run printed every canonical cell, then stopped on a KeyError
  in the word line (it read `pass_`; G11R1's `gsum` names the key `row_pass`). The fix (584b085be2) touches only that line.
  The full re-run reproduced the canonical cells digit for digit, and it is the run reported.
