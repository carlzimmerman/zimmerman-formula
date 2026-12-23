# BRK1 frozen criteria: how hard does what surrounds a galaxy brake its companions?

2026-12-22. Committed alone, before any companion was counted by its mass on the sky here. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt never pooled; none enters the words. "Cold" means cold dark energy, never a particle.

## Question
A companion moving through mass pulls a wake behind it, loses speed and sinks into its galaxy. Mass that brakes must be there. A law that only strengthens the pull of the stars has nothing to brake with at 30 to 500 kpc. So the number of heavy companions left round galaxies weighs what surrounds them by its recoil, not by its pull.

**f** = braking over that of the simulated, ordinary halo with the same pull. What is on the table:

| what surrounds the galaxy | f |
|---|---|
| nothing that can recoil: a law on ordinary matter, or a cold part held stiffly in place (FRB1's S) | 0 (only the stars brake) |
| an ordinary cold halo, or a cold part that moves as the mass it is (FRB1's H) | 1 |
| the soft clock of form B's action (FRB1, for star clusters, on elongated orbits) | 1.4 to 5.5, if galaxies behave as clusters do |

A second reason to ask: WFI10 found that halos as light as bent light says (0.33, 0.23, 0.47 dex below the simulation's) should have far fewer companions than the sky shows. Weak braking lets companions pile up. Can it save the light halos?

## Known before this file (not blind)
- WFI5: companions of all masses together, sky over UniverseMachine, by ring and host class (30 to 100 kpc -0.37, heavy hosts -0.40 in ln). WFI10: 1.05 / 0.94 / 0.67 by host class. So the mean level is known, and f near 1 with halos near the simulation's is expected.
- WFI5's program also printed, without a word, a split by the companion's mass over the host's in three coarse bins (`wfi5_main.out`, last part). **I have not read those lines.** My search of the record found no other split.
- Brighter hosts' orphans (companions the simulation follows by formula) are doubtful: WFI5.
- FRB1, SSC1, SYN20 to SYN24, MGP1, WGH1, CLF4: braking of star clusters, the drift of the Magellanic Clouds, pairs. Never braking of companions by numbers.

## Forecast (`brk1_orbits.py`, before this file; no sky)
Halos grow and take in companions at the published mean rates (Fakhouri et al. 2010, numbers seen in a summary only), on arrival orbits measured in simulations (Jiang et al. 2015, table 2), in an NFW halo with stars, with Chandrasekhar's braking times f and tides (Jiang & van den Bosch 2016). The pull is the same for every f. Without braking, companions of 0.05 to 0.6 of the host's halo are 3 to 7 times more numerous.

Each simulated companion of a lone host is then weighted by N(f) / N(1) at its mass ratio, distance and host mass. Neighbours that are not the host's own keep weight 1.

**Known answer 1, seen.** The model must repeat the simulation's own companions, whose halos are ordinary. My first version did not: it needed 0.31 to 0.46 of normal braking, because its companions started on orbits that were too small. With the published arrival orbits it needs **0.63** without orphans (spread 0.19 in ln over masses and distances), 0.44 with all of them. The constant is set to 0.63 and f is counted from there; 0.44 and 1.0 are rows.

**Known answer 2, seen.** Planted f of 0 / 0.35 / 1 / 2.5, with halos lighter by 0.4 / 0.2 to 0.4 / 0 / 0 to 0.1 dex, came back as 0 to 0.05 / 0.27 to 0.42 / 1.0 / 2.0 to 2.5 (three draws each, sky errors guessed). A first way of fitting, in logarithms, failed this and was replaced.

## Data and measure
As WFI5, its library unedited: DESI DR1 group catalogue repaired by MSS1, 2,720 square degrees; UniverseMachine DR1 at z = 0.19; hosts of log star mass 10.6 to 11.7 with no measured galaxy above their star mass less 0.15 dex within 1 Mpc and 1500 km/s; three redshift samples; rings 30, 60, 100, 150, 250, 500 kpc, ring 700 to 1000 taken off; pairs and hosts weighted for missing redshifts. **All hosts together, no colour.** New: companions split at log star mass 9.5, 10.0, 10.3, 10.6, 10.9, 11.55. The simulated hosts are given the sky's own mix of star masses in steps of 0.05 dex. Sky errors from 200 redraws of hosts, box errors from 27 parts.

## Fit
Free: f; the share o of orphans that is real, 0 to 1; one factor h per host class for the halos' mass at equal star mass, -0.5 to +0.1 dex (hosts reweighted by halo mass). Errors beside counting: 10 per cent per cell, 7 per cent common to a companion bin in a sample, 7 per cent common to a ring. Cells where the simulation's count is above 4 sky errors.

If the best fit has a chance below 0.01, the 10 per cent is raised to 15, 20, then 30, and the first that passes is used. If 30 does not pass, all words are CANNOT TELL.

## Words
"Worse" = difference in chi-square plus ln of the determinant, best o and h each time.

1. **Is there braking?** Three worlds without it: none at all; the host's stars only; the host's stars ten times over (a law that strengthens their wake).
   - **BRAKING SEEN**: each worse than the best f by 25 or more, in the main fit and in every row. **[FRAGILE]** if a row gives less.
   - **NO BRAKING SEEN**: one of them within 4 of the best f in the main fit. Else CANNOT TELL.
2. **How strong?**
   - **LIKE AN ORDINARY HALO**: best f from 0.67 to 1.5 in the main fit, 0.5 to 2 in every row.
   - **WEAKER**: 3-error range of the main fit below 0.7 and every row's best below 0.7.
   - **HARDER**: 3-error range above 1.4 and every row's best above 1.4.
   - Else CANNOT TELL. The word of the main fit alone is printed beside it.
3. **Can weak braking save the halos that light asks for?** h fixed at -0.33 / -0.23 / -0.47.
   - **IT CAN**: some f fits within 9 of the free fit. **IT CANNOT**: 25 or worse for every f. Else CANNOT TELL. The f it asks for is printed.

**Rows:** model constant 0.44; 1.0; tides at half and at 1.5 times the strength; companions lost at 0.006 and at 0.05 of their mass (not 0.02); area 2600; 3000; hosts not weighted; from 60 kpc; from 100 kpc; without companions above 10.9; common errors 15 per cent; Simba in place of UniverseMachine (no orphans there; small box). Printed without a word: red and blue hosts apart, each redshift sample, each host class.

**Second program:** written from this file alone by another hand that does not open this lane's outputs. A word is FINAL if both agree, else OPEN.

## What each outcome would mean
- BRAKING SEEN: whatever surrounds galaxies takes up momentum as mass does. Any theory in which galaxies gather as usual and the extra pull is only a law on ordinary matter, or a field held in place, fails here. It is no success of form B as against ordinary halos.
- WEAKER, or IT CAN: part of the pull has no recoil. That would speak for a law beside a lighter halo.
- HARDER: what FRB1's soft clock would do.

**Limits stated now.** Growth and arrival of companions are those of ordinary cosmology; form B shares them, a pure law without a cold part has no worked-out growth, so for it the word is conditional. One simulation carries the count at f = 1. The soft clock's braking was computed for star clusters only.

**Expected:** 1. BRAKING SEEN 0.85, fragile 0.1. 2. LIKE AN ORDINARY HALO 0.5, CANNOT TELL 0.35, HARDER 0.08, WEAKER 0.07. 3. IT CAN 0.35, IT CANNOT 0.35, CANNOT TELL 0.3.

Termination line: BRK1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
