# Carl's decision, 2026-12-21 (b): which curves decide gate G12 (the Gaia DR4 Milky Way rotation curve)

**Decision.** Gate G12 is decided by published Gaia DR4 measurements. The curve this project built itself (SB1, repaired or not, and any later one) is printed as information: it can no longer pass the gate, fail it or
block it.

**Why.** Until now a row failed only if all analyses agreed, and the self-built curve was one of them (decision 2026-11-25, section 2). That curve could hardly fail form B whatever the Galaxy looks like (MGR1, T2), so it could
block a fail found by a better curve. The change makes the gate easier to fail and harder to pass.

## The rule, per footing (never pooled)

1. **Rows and labels stay as they are:** MWB1's curve rows and LFL1's rows, both scorers unedited, the paper's reference fit. A published analysis counts as section 4 of the decision of 2026-11-24b says. Its vote on a row is
   *against form B* if MWB1 reads FRAMEWORK-EXCLUDED or BOTH EXCLUDED there, or LFL1 reads PREDICTED HALO PREFERRED. A row goes against form B if every published vote on it does.
2. **A whole curve votes if**
   - the correlation between its points is known: a covariance, posterior samples, or independent bins;
   - it states its common errors (R0, the Sun's velocity, distance scale, tracer corrections, motions that are not steady circles). A part the paper puts a number on but leaves out of its errors is added as a common error
     (CFG553, sections 4 and 5);
   - and, unless it goes against form B, it could have: with at least one of the four halos predicted in advance in place of the measured speeds, at the curve's own radii and errors and without noise, LFL1's gap is -9 or lower
     (the line of MGR1's T2). Example: 3 % per point out to 27 kpc with a common error of 1 % is enough on both footings (-12.6 / -10.2); with a common error of 2 % it is not enough on canonical (a521e7c0ad).
3. **The word.** **FAILS** if at least one row goes against form B. **PASSES** if no published vote goes against form B and at least one whole curve votes. **NOT DECIDED** otherwise, which includes published votes that differ;
   before, differing labels counted as a pass.

**State today.** NOT DECIDED on both footings; the card stays 9 PASS / 4 FAILS / 4 NOT DECIDED.

## Not blind: what was known when this was written

- **Monari et al. (arXiv:2612.31334, Cepheids).** V(20 kpc) = 217.9 +- 2.8 km/s lies 4.7 sigma above form B canonical and 2.1 above alt. With its seven points taken as independent, the whole curve goes against canonical (gap -19.2;
  -10.1 with the paper's 3 km/s for streaming added) and reads level on alt (-1.5 / -1.8). The points come from one smooth fit whose covariance is not published yet, so the curve has no whole-curve vote today.
  **That condition is what keeps canonical from a fail today.** Lane MCC1 had set the same condition before its score, after reading the paper (83ce5ecb25). When the covariance is out the curve votes, and a fail on canonical is then
  a likely outcome. The paper's second fit (uniform priors) reads level on both footings; the reference fit is the one that votes.
- **Dillamore et al. (arXiv:2612.25297).** V(20 kpc) = 214.9 +- 3.5 lies 2.9 sigma above canonical, just inside the line of 3. So both published values at 20 kpc lean against canonical, but only one is past the line, and the row
  does not go against form B.
- **Khoperskov et al. (arXiv:2612.26826).** V_c(R0) = 236.8 +- 2.1: level on both footings.
- No other published Gaia DR4 circular speed of the Milky Way is in the record (scans DR4LIT1 to DR4LIT9, ARX1). A new search of all papers since 2 December starts only after this file is committed.

## What does not change

The sealed rows' own labels (decisions 2026-11-24b and 2026-11-25), both scorers, the text of the gate table (ARA3) and today's first decision on this gate (442a46739f, public as 0c8992e3ea). `README.md` is not edited; `STANDING.md` gets one item.

This file is committed alone, before the script that applies it. kappa = 1/2, 5.41 and L* FITTED; nothing here says the data favour the framework.
