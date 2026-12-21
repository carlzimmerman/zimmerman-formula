# SHO7 departures

1. **A fitting error was found and fixed after the first real-data result had been seen.** The per-galaxy minimiser clipped each
   nuisance step separately, which bent the step, so a few galaxies (NGC0801, NGC5371, UGC09133 and others) stalled far from their minimum when
   the velocity errors were small. The baseline (fitted floor) was not affected; the 5 km/s and no-floor variants were.
   It was caught by refitting every configuration with a second optimiser. The step is now shortened as a whole. Everything
   was rerun, mocks included. Baseline T unchanged. The floor shift went from 0.078 to 0.050 dex, sigma_T from 0.198 to 0.188,
   |T|/sigma_T from 1.44 to 1.52 (canonical) and 1.86 to 1.96 (alt). No word changed. A check with 20 random
   starts per galaxy in each floor mode was added to sho7.py.
2. The plan says 0.05 dex on the systematic part makes the word UNDECIDED. For F4 this overrides the frozen rule, which alone
   would give FAILS; both are stated in RESULT.md. For F1 and F2 it changes nothing.
3. Run time: the fit takes about 7 minutes and the mocks about 2 on 4 processes, not one minute; the grids were not thinned.
4. Added beyond the plan: likelihood difference between families with its galaxy-to-galaxy error; a bulge-galaxies-only
   subset; a second optimiser on every configuration (sho7_check.py).
