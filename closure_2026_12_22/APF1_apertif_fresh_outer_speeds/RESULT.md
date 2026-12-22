# APF1 result: the law's forecast carries over to fresh galaxies on canonical, fragile; alt not decided; and it is no argument against ordinary halos

2026-12-22. Rules `FROZEN_CRITERIA.md` (committed alone in c18885949a, before any row was fetched). Data: Apertif rotation curves, VizieR J/A+A/714/A250, [arXiv:2610.20718](https://arxiv.org/abs/2610.20718).
Information only; adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.

| | canonical | alt |
|---|---|---|
| **frozen word** | **FORECAST REPEATS, FRAGILE** | **NOT DECIDED, FRAGILE** |
| second program, blind | FORECAST REPEATS, FRAGILE | NOT DECIDED, FRAGILE |
| galaxies | 178 of 568 | same |
| measured over forecast speed, law (A) | -0.029 dex: 6.5 per cent slower, 1.7 errors | -0.047 dex: 10 per cent slower, 2.6 errors |
| trend of that per factor ten in mass (B) | -0.009, 0.6 errors | -0.008, 0.5 errors |
| the record's counted halos, same trend | -0.057, 3.2 errors: BREAKS | -0.057, 3.0 errors: BREAKS |
| law ahead of them in -2 ln L | +23.0: LAW NEARER | +18.5: LAW NEARER |
| law ahead of halos tuned on SPARC | +7.1: LAW NEARER, just | +2.5: CANNOT TELL |

## In plain words

Nothing was adjusted to these galaxies. From their stars and gas alone the law gives the outer speeds with no trend in mass, as on SPARC. On average they turn a little slower than it says.

## What speaks against making more of it

1. **Published halo recipes do as well** (after the fact, `apf1_after_rivals.out`, canonical). The frozen rival was one recipe, the record's own count. With halo masses from star masses the law's lead is +7.0 and +2.5 (Moster et al. 2013) and -1.4 and -5.9 (Behroozi et al. 2013). **So "ordinary halos drift with mass" holds for the record's count, not for ordinary halos in general.** Lane DSC1 takes this up with fair halos.
2. **Stars.** With stars 1.4 times heavier the word is FORECAST BREAKS on both footings; the z band gives NOT DECIDED (canonical) and BREAKS (alt).
3. **Distances.** The catalogue uses a Hubble constant of 75; both footings rest on 67.4. Moved there, the law's miss grows to -0.051 (2.5 errors) and -0.069 (4.1 errors). The rules did not foresee this variant (`apf1_after_dist.out`).
4. **Spread.** Beside its errors the sample scatters by 0.077 dex about the law; the made-up samples of the rules had 0.01 to 0.04. **The errors in the table above are therefore too small.** With the real spread the law is 1.4 / 2.0 errors off and the counted halos' trend 2.2 / 2.9: STRAINED rather than BREAKS.
5. **Where the spread comes from: the tilts.** The law's miss goes with (tilt from gas - tilt from starlight), rank correlation -0.44. Where both agree within 10 degrees (108 galaxies) the spread falls to 0.040 and the law reads -0.014 / -0.032 with no trend; at tilts 50 to 75 (76 galaxies) 0.020 and -0.002 / -0.020. This cut was chosen after the misses were seen. With starlight tilts for all, the law shows a trend of +0.019, 3.1 errors.
6. **Gas.** The rings hold 0.67 of the listed gas mass; carried outwards with their last slope, 0.94. If the profiles were too low everywhere, the law would miss by -0.052 / -0.069 and BREAK in the second program. If the missing gas lies beyond the last ring the words stay. The paper takes the total from wide circles because its masks lose faint gas, and the shortfall goes with signal-to-noise: that speaks for gas at the faint edge, but does not prove it.

**What the catalogue's authors say themselves** explains the sign of the misses: their fits overestimate tilts below about 40 degrees, which makes speeds come out too low, and weak outer gas also gives speeds that are too low. The second program sees the last ring 0.018 dex low against the one before, for every forecast alike.

Size at given mass, strength of pull and number of rings show no link with the misses. Gas share: none clear here (chance 0.05), -0.15 +- 0.05 in the second program.

## Other samples, for balance

- SPARC graded the same way: law HOLDS on both footings, no trend. Known to everyone, no evidence.
- WALLABY (lane CFG584): the law's misses fall with mass, -0.07 per factor ten, 2 errors. That is against the law, and not seen here.
- PROBES (lane SHO41): neither disc law confirmed.

## Files

`apf1.py`, `apf1.out` (frozen run), `apf1_after.py` and its four outputs (after the fact, decide nothing), `apf1_light.py` (starlight scale), rehearsals, `DEPARTURES.md`, `BLIND/`.
