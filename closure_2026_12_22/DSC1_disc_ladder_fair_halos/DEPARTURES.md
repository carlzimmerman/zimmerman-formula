# DSC1: departures and slips

1. The rules say 13 sound speed-picked giants in variant v3. One of them, UGC 2885, is already on SPARC's rung, so 12 enter.
2. **First version of `dsc1_after.py`** used a fitter that got stuck: two freer halo models came out worse than the tighter ones, which cannot be. Mended (several starts, downhill steps only, and a check that more freedom never fits worse) before any row of it was quoted.
3. The frozen fit takes the shared scales as linear. Solved without that, the leads are +75, +49, +16, +33 in place of +75, +48, +16, +36: no word changes.
4. Rung A keeps 18 of the 23 super spirals: the others lack a second speed or lie outside the tilt range.
5. "The MEAN halo mass at given star mass" in the rules can mean the mean of the log (used here, lighter halos, kinder to them) or the log of the mean. The second program used the latter first. Both are given in RESULT.md; the frozen word is the same.
