# DR4PZ1 departures (append-only)

Criteria: `FROZEN_CRITERIA.md` (eda2ff84b7). POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
and P9 stay ADOPTED. Adopts nothing.

**D-PZ1-01 (check K2 missed its tolerance by 0.0001; nothing changed).** K2 asked the S0 pools to reproduce DR4UX1's within 0.003
in value and 25 % in error. Three of four pools do; U's mid pool reads +0.0514 +- 0.0084 against DR4UX1's +0.0545 +- 0.0090, a
difference of 0.0031. DR4UX1's U numbers came from DR4SX1's skies (seeds 20261205000 + k) and DR4SX1's bootstrap; this lane uses
ASX1's skies for U (seeds 20261231000 + k, reproduced bit for bit by check K1) and its own bootstrap stream, as the criteria say.
A 0.003 move is about a third of the pool's sigma, the size of a sky-and-bootstrap realisation change. The lane's own S0 is the
baseline of every change it prints, so the scan is internally consistent. The check is recorded as FAIL; no number, rule or word
was changed because of it. (Found after the run; the criteria did not say what a K2 miss does.)

**D-PZ1-02 (S0 and the grid point b = 0 use different bootstrap streams).** The scan value S0 and the grid point b = 0.000 are the
same transform and share the same 64 skies, but their bootstrap seeds differ (scan index 0 against grid index 108), so D reads
+0.0553 at S0 and +0.0582 at b = 0. Q3 and the word use the grid throughout (D(S0) in the word rule is the grid's b = 0 value, the
grid being the object the criteria define Q3 on). The S0 row of the scan table is the baseline of the scan-list changes.

**D-PZ1-03 (where the pipeline copy ran).** The byte copy of the frozen pipeline was placed in this lane folder (`_run/`, removed
after the runs; sha256 checked equal to the frozen file) and run with its working directory and the shifted catalogues in the session
scratch. Nothing of the frozen file was edited.
