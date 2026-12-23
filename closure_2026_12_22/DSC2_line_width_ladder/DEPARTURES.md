# DSC2 departures and open choices

1. The rules say "DSC1's four halo models, unchanged"; DSC1's rules say "mean halo mass at given star mass". The program takes the mean of the LOG mass (lighter halos, kinder to them). The log of the mean mass is given beside it (`dsc2_after_halos.out`). The lane word stays CANNOT TELL by the size of the leads, without new made-up samples.
2. The width program was changed after the rules were committed and before the run: it now also writes the list of galaxies kept out (`used_in_width.json`). Its numbers did not change. Program and checks were committed before the frozen run.
3. All 57 galaxies matched to a rotation curve were kept out, not only the 44 used in the fit.
4. A first version of `dsc2_after.py` also cut on the measured speed (60 to 230 km/s). That selects on the outcome and bends the answer by itself; it was removed and nothing rests on it.
5. A1: variant w9 (exact width of the true masses behind a measured one) is not in its rules; it was written before the run and changes nothing. `dsc2_alike.py` was written after A1's result and decides nothing.
6. A1: the best star-mass error lies at the lower edge of the allowed range, 0.04 dex, for the law and for all four recipes. A more realistic error widens the law's lead (`dsc2_spread.out`, misfits over e).
7. A2: the rules join Simba's dark mass inside 30 kpc to that inside r2500 by a power law. Where the two radii lie within 30 per cent of each other (28 per cent of the halos) the slope is not defined; r500 takes the place of r2500 there. Found and fixed while the table was built, before the checks and the run.
8. A2's outputs were finished before the computer restarted on the evening of 22 December and were committed after it, unchanged. The blind reader's scratch folder was lost in the restart; its programs were recovered from its own log and run again.
