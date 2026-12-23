# GWP3B: blind second program, plan. Written before any run of this folder

2026-12-23. Read: the frozen page of GWP3 (and earlier those of GWP2 and GWP1). **Not blind to my own GWP2B numbers,** nor to what the GWP3 page says about GWP2's first grade.

Copied from GWP2B: `shell.c`, `model.py`, `grid.py`, `score.py`, `gal.c`, `galrun.py`, `galgrade.py`. One change of physics: with `fall` = 1 the switch speed is s_c H0/H(z) at every step, in the push and in the loss (one function, `scz`, in each program). `fall` = 0 is GWP2B.
Settings: OWN s_c(0) = v*/sqrt 2, SCALED s_c(0) = 0.3094 v*, v* = a0/(64.1 H0). tau 2, y0 0.08, power 8, sideways motion 0.35.
Resolution of GWP2B's voting runs: clusters 20,000 + 4,000 shells, step 0.05; galaxies 4,000 shells at 1e11, 2,500 at 1e9 and 1e10. Control: GWP2B's stored runs without push (the switch does not enter them). Sabotage, ten times the speed: 8,000 + 2,000 shells.
Known answer (a): one cluster and one galaxy against GWP2B's stored runs, asked 1e-9. (b): `scz` as called from both programs at z 0, 1, 3 against the formula, 1e-6. (c): sabotage must not read FITS.
