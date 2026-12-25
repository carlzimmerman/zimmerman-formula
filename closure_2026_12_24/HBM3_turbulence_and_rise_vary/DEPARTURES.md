# HBM3 departures

**D1, 2026-12-25, before any fit.** Check of the program, `hbm3_check.py`: with all weight on one node it must equal HBM1's function. The first version did not (velocity kernel cut too short, small likelihoods dropped to zero); repaired, it agrees within 1.4 in log likelihood, most points within 0.15. HBM2's FAST rows are not run.

**D2, 2026-12-25, while the last two skies ran and before any real fit.** The inner sum of `core.c` is laid out anew for speed; on 80 calls it gives the same log likelihood to 1e-13. Chain lengths, not fixed by the page: 48 walkers x 2800 steps (1000 dropped) for main runs, x 1600 (600 dropped) for the counted rows, to finish in hours, not a day. The real fits start by themselves only if the score of all 16 skies reads PASS (`hbm3_all.sh`).

**D3, 2026-12-25.** The machine restarted after 14 skies, before any real fit. `hbm3_all.sh` now skips finished pieces; skies 14 and 15 are run with the faster sum of D2.
