# Review B of OBS, LIT and BHV

2026-12-22. Information only; adopts nothing; kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled.

| route | verdict | word |
|---|---|---|
| OBS | UPHELD WITH CORRECTIONS | PROBABLE RANGE stays, both footings |
| LIT | UPHELD WITH CORRECTIONS | MISS stays, both footings |
| BHV | UPHELD WITH CORRECTIONS | VOID stays, both footings, for a narrower reason |

No repair gives kappa. No door is reopened.

## OBS

**Redone with my own program** (`obs_check.py`, other ripple formula): main case median 0.092, chance 5.0 per cent (route 0.090, 4.8). Above 1e11: 2.4 (2.2).

**The word** is fair: the criteria define it as a distribution from stated priors. The outcome hangs on the way observers are counted and on the prior. The causal patch puts us on the other side of the median, but still inside its 95 per cent range. Only small halos and stars put us outside.

Corrections, by weight:
1. **The outside comparison is one-sided.** Only the harshest chance is quoted (Sorini, 0.5 per cent). With the same flat prior, [Sudoh et al.](https://arxiv.org/abs/1607.00180) find 6.7 per cent and [Oh et al.](https://arxiv.org/abs/2209.08783) 13. Sorini's Table 1 lists the latter. Say: published chances run from 0.5 to 13 per cent.
2. **Late infall: the stated direction (smaller kappa) is wrong.** I let one galaxy's extra pull act on smooth surroundings (upper estimate: isolated, no outside field). At our vacuum energy a Milky Way finally captures about 7 times its halo's mass, so the effect is large. It then runs out of matter, and mostly cancels in the weighting. Main median rises to 0.106 to 0.115; the chance becomes 3.0 to 6.4 per cent. Halos above 1e11: median up too, chance 1.2 to 2.6 (without: 2.4). "Hardly" holds within a factor of 2, given usual growth.
3. **A published tie exists.** [Sanders 2001](https://arxiv.org/abs/astro-ph/0011439), extending Milgrom 1989, argues that with modified dynamics structure grows fast only once Lambda dominates, so observers appear then. It explains "why now", not the ratio, and reverses the route's premise that Lambda only stops growth. The adopted theory uses usual growth, so the word stands; name the premise.

**Joint selection on a0 and Lambda.** We know our a0. If the two priors are independent, the answer is the slice at that a0, which is what OBS computed. Without it the ends of the a0 range decide. Only a prior linking the two could help; that link is the missing physics.

## LIT

**Pages opened:** 2606.20036, 2506.14182, 2603.21302, 1302.3226, 2507.22096, 2411.07301, 1801.08781, 1412.7246, 2302.13820, 2601.04290 and 2602.14515 (v1, v3) as text; 2608.07112 and 1611.08403 as abstracts. Rows hold.

**The slip in 2507.22096 is real.** The formula has 1/(16 pi^2). E_Planck^4 is 2.2e76 GeV^4; with the factor it is 1.4e74. The paper prints 2.0e76, and also 5.15e96 kg/m^3, which is exactly the value without the factor. Counting 16 gluon states does not rescue it (still 20 times short). With the paper's own N the result is 320 to 390 times too small. Even as printed it gives 0.44 of the measured value, not 1. The journal's version was not read. Suggested wording: "the printed number leaves out the formula's factor 1/(16 pi^2)".

Corrections, by weight:
1. "Selection by observers got worse" is not a fair summary (OBS, 1).
2. **QCD size.** It goes as the sixth power of the QCD scale. The range 0.22 to 0.89 needs 100 MeV; 200 MeV gives 14 to 57. The paper says c_H absorbs this, so "one guessed coefficient" hides a choice of scale. The flat-space energy is also subtracted by assumption.
3. **Missed:** [Perez and Sudarsky](https://arxiv.org/abs/1711.05183): Planck-scale graininess lets matter leak energy at the electroweak time. Size about 4 alpha times measured, alpha unknown, no cosmology put in. Older than 2024, as are other rows. It gives no a0.

25 further searches found no paper that derives the ratio.

**Can one QCD term give both?** In form, yes. Let sigma = rho/H. If a0 = q G sigma, then kappa = q sqrt(3/(8 pi)): c_H and the QCD scale drop out. Only q is missing (1.45 for one half).
- Round 1 (already in LIT's table), a sheet's pull, q = 2 pi: 2.17. MISS.
- Round 2, stated first in words: near a galaxy the rate H becomes sqrt(H^2 + g^2/c^2). The idea's sign makes gravity weaker, so no flat curves. The opposite sign is unstable at weak pulls and has size 4.34. MISS.

## BHV

**Redone:** both histories agree (74 and 47 per cent of ordinary matter left).

**Is VOID too harsh?** No, but the reason matters. The size is fitted and the law is put in, so the frozen word applies. No premise is shown false: the evidence is 2 to 4 errors and mostly fails for light births.

**Do published fits prefer it?** No. [The DR2 paper](https://arxiv.org/html/2504.20338v2) calls the slow history indistinguishable from a constant and the steep one disfavoured at about 2 sigma. BHV omits that supernovae make it worse: 5 to 10 (slow), 14 to 22 (steep). In its favour: H0 and neutrino masses.

Corrections, by weight:
1. **Census, too strong.** Bursts weigh gas along the way, when less was used up. Averaged to redshift 1 the model keeps 0.79 / 0.57, so 2.5 / 4.2 errors, not 2.9 / 4.9. The authors claim agreement with older censuses; say so.
2. **The census tests star formation as the birth clock, not growing holes.** Holes born at redshift 10 need 1 per cent of ordinary matter. Repair tried: early birth. The census is then safe, but the vacuum is a plain constant with a free amount: TRADE.
3. The "50 worse" model (2507.03408) is a different one; drop it.

## Checks
Two scripts; both controls exit 1 as wanted. Lean files read, not recompiled; the statements say what the RESULTs claim, and are simple algebra. New kappa values tried: 0.345 (q = 1, no reason for it), 4.34, and the OBS medians.
