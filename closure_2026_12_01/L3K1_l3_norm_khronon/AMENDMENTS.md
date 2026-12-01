# L3K1 AMENDMENTS and departures (criteria 934f0598a1)

No graded line, word rule or input was changed after the criteria were frozen. Everything below is either a script-level
fix or a departure that the record should know about.

## A1. C5 comparison form (before any graded number)

The first run of l3k1_sym.py printed C5 FAIL and "ALGEBRA FAILS".

- **Cause.** The check compared mu_EL = x/(w + x^3)^(1/3) symbolically with x/w^(2/3) without using the constraint C4.
  The two are the same expression once the constraint is used: on C4, w + x^3 = w^2.
- **Fix.** The check now compares mu^3 with x^3/w^2 and substitutes x^3 = w^2 - w. The residual is then 0.
- **No physics changed.** The derivation itself is untouched.
- **Kept on record.** The first output was not kept, and this note is the record of it.

## A2. Q5 plant-module import name (before any graded number)

The first build of l3k1_ko2B.py imported the mu module as `LM`. That name is already used in the copied RGK1 code (the
log-mass grid), so the L3K1 plant run stopped with an AttributeError before any number.

- **What the LAW run did.** It completed under that first build. In LAW mode the mu module is never called, so the
  collision could not affect it.
- **Fix.** The import was renamed to `L3MU`. Both plants were then rerun from the final script. The committed
  l3k1_ko2B_LAW.* and l3k1_ko2B_L3K1.* files come from that final script.

## D1. KO2 cache (departure, stated)

- **Which cache.** The Q5 runs read a KO2 cache outside the repo: the cache RKB1 built, with the 230 Mpc columns, the
  in-pass sums and the 2401 x 1681 tables.
- **Why this is safe.** The copy's own KA-B5 check reproduces ko2.json's data readings to 2e-16 on both footings, so the
  cache matches KO2.

## D2. Q4b solver runtime (information)

E2's Route A solves converged in about 1.5 s each at RES_A, and KA4 reproduces E2's committed number to 4 significant
figures.

A POST HOC spot check, not committed as a script, was run on the L3K1 law at RES_A (alt E3 and canonical E0):
- the solves converged in 25 and 33 iterations, with a final relative change of 9e-14, well inside the 800-iteration
  cap;
- refining the grid to 80 / 128 changes Q2 by -0.3 %.
