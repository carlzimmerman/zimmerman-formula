# HOD1B brief: a second program for meetings that cost nothing below a floor, beside a growing disc

2026-12-25. Written for someone who has seen neither the first program nor its results. Committed alone. **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 FITTED; the floor's number by hand; one footing only here, alt (a0 1.1312e-10 m/s^2). Cold dark energy, never a particle. No download.

**Not to be opened:** `closure_2026_12_25/HOD1_*`, `closure_2026_12_25/HOD2*` (any file), their folders under `_external_data` except the inputs named below, the git log, and the memory notes. **Free to use:** the earlier blind program of a flat galaxy, `closure_2026_12_24/FDS1B_blind_flat_disc/` (fds1b.c, fit.py, its RESULT_BLIND.md). It has gravity, the push, the bits, the meetings and the reading of the 14 pulls.

## What to add to it

One rule in the meetings. Two calm bits that touch with a relative speed below a floor w_c pass each other without loss: nothing changes. At or above the floor, and in every touch with charge that is not calm, the program's own law of meetings holds unchanged.

w_c = C y / w_b, with C = 2, w_b = 900 km/s (the program's own), and y the depth of the push at the place, the mean of the two bits' depths: y = (potential of the push at its outer edge) - (potential of the push at the place), positive inside, 0 outside, in (km/s)^2. It is the push's potential alone, without the ordinary matter's.

## Known answers, before the runs

1. C = 0: the earlier program's own answer for the growing galaxy.
2. A uniform gas with one spread of speeds s one way and a floor given by hand: the loss per time against the textbook integral. The share of the loss that is left is erfc(q) + sqrt(2x/pi) exp(-x/2) (1 + x/3), x = w_c^2/(2 s^2), q = sqrt(x/2). Line 3 per cent.
3. A floor above every speed must give the earlier program's run without meetings.
4. The step: without damping a long step can feed energy in. Show on one run that half the step changes share and strength by less than 0.05 and 0.02.

## Runs

Alt, four growths: supply 20 and 60, growth 1 and 0.5. Halo shells: `_external_data/hod1/shells_alt_aa{1,0.5}_fs2_k500_rat{20,60}_tau1.5_tg3.txt` (made with the same floor); ordinary matter: `_external_data/fds1/matter.txt`. Disc gathering round 3 billion years with spread 1.5, from 3 billion years to today, as in the earlier program. At least 60,000 bits at supply 20 and 90,000 at supply 60. If time is short: supply 20 growth 1, then 60 and 0.5, then the other two.

**Reading:** share, strength and the 14 cold pulls over the last billion years, as `fit.py` reads them.

**Lines, fixed now, for whoever holds both programs:**
- The two AGREE on a run if the shares lie within 0.15 of each other and the strengths within 0.05.
- The second program's pulls go through the same Milky Way fit. It BEARS OUT the first program's word if at least 3 of its 4 growths fall on the same side (pass or fail) as the first program's.

Machine: shared and busy. At most three runs at a time, one thread each.

Report: `RESULT_BLIND.md` in this folder: share and strength of each run, the pulls, the known answers, how far the answer moves when a run is changed, what was hard. Plain words, no home paths, no names. Commit nothing.

Termination line: HOD1B; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
