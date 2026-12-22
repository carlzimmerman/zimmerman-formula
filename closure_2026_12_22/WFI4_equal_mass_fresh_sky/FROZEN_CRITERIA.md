# WFI4 criteria: at equal star mass, do galaxies on fresh sky pull as ordinary halos do?

2026-12-22. Committed alone, before any companion speed of this sky was read for this question. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## Why

WFI2's addendum A8 found that companions of lone galaxies in DESI move, at equal star mass, as ordinary simulated halos say (1.02 and, blind program, 1.06; error about 0.06), that blue galaxies pull less than red ones (0.61 to 0.70), and that a law fed by plain stars falls far short. That test was thought of after the numbers were known. Here the same question goes to galaxies that were not in it, with the rules first and the known faults repaired.

## Data

- **Fresh sky, gives the words:** SDSS main-sample galaxies with no galaxy of the DESI group catalogue within half a degree: 451,727 galaxies, about 5,600 square degrees. Red or blue from the spectrum, taught on DESI's repaired label (right for 94 per cent). Star mass on DESI's scale (LDR1, amendment A1).
- **Old sky, rehearsal:** SDSS galaxies inside DESI's area, about 2,200 square degrees. Read first. It gives no word.
- **Box:** UniverseMachine, seen by an observer with the same distance scale (H0 70), star masses matched to the same sky by number per volume.

**Already known about the fresh sky:** speeds of lone **red** galaxies against what they hold (LDR2, LDR3 criteria). Nobody compared all galaxies, or blue ones, with halos at equal star mass there. Counts are in `wfi4_counts.out`: 8,796 companions of lone hosts, 697 of them round blue ones.

## Measure

- Hosts: log star mass 10.6 to 10.9 to 11.2 to 11.7, no neighbour within 0.15 dex or heavier inside 1 Mpc and 1500 km/s.
- Three shells, each with companions down to a star mass that is seen throughout: redshift 0.02 to 0.05 (9.8), 0.05 to 0.08 (10.3), 0.08 to 0.11 (10.5). Companions at 30 to 300 kpc and beyond 55 arcsec, where two fibres fit.
- Width of the companions' speeds, a bell on a flat floor, in nine classes. Pull goes as speed squared. **f** = pull on the sky over pull of the box, mean of the nine classes with weights from the errors.
- The box loses close pairs as the survey does (65 of 100 inside 55 arcsec), 2 in 100 anywhere, and carries redshift errors of 20 km/s per galaxy.
- Errors: 40 patches of sky and 27 parts of the box left out in turn; 0.06 added for choices made (from A8's two programs).
- Law: companions of the host's own halo are moved as the law would move them, fed by N star masses plus the companions' stars.
- Blue over red: ratio of pulls at equal star mass in the two lighter classes, over the same ratio in the box. The box's blue galaxies are chosen in two ways that know no lighter halo by hand: at random at equal star mass (link 0) and by its own star formation. Link 0.42, which fits DESI, is given beside them.

## Forecast from the box alone (`wfi4_forecast.out`)

| | pull over ordinary halos |
|---|---|
| ordinary halos | 1.00 (planted: 1.01, 0.99, 0.97 +- 0.02) |
| law, 1.15 star masses, canonical / alt | 0.44 / 0.47 |
| law, 2 star masses | 0.53 / 0.57 |
| law, 7 star masses | 0.87 / 0.93 |

## Words, all galaxies (per footing)

| word | when, with the error that includes 0.06 |
|---|---|
| **ORDINARY HALOS AGAIN** | f from 0.85 to 1.15, and the law with 2 star masses at least 5 errors too weak |
| **THE LAW ON STARS** | f below 0.75, and within 2 errors of the law for some N from 1.15 to 2 |
| **NEITHER** | f at least 3 errors from 1 and outside 0.85 to 1.15, and not THE LAW ON STARS |
| **CANNOT TELL** | anything else |

## Words, blue against red

| word | when |
|---|---|
| **BLUE PULLS LESS AGAIN** | ratio at least 3 errors below 1 with both ways of choosing the box's blue galaxies |
| **DOES NOT REPEAT** | within 2 errors of 1 and at least 2 errors above 0.61 with both |
| **CANNOT TELL** | anything else |

**FRAGILE** if a row of `wfi4_run.py rows` changes the word: area 5 per cent either way; 0.1 and 0.2 dex more star-mass scatter in the box; lone by 0 and by 0.3 dex; Wisconsin's own star masses; no or all close pairs lost; redshift errors 0 and 30 km/s; spectra without a warning; heavier companions. **HANGS ON THE DRAW** if one of three random draws does.

Given beside, no word: inside 150 kpc against outside (DESI: 1.15 against 0.95), the trend with star mass (DESI: falls), star masses the law needs.

## Checks

Planted halos and planted laws come back (above). Partners taken 6000 km/s away must show no companions. A second program, written from this page alone by someone who has not seen a result, is run whatever the word; if it differs, the first line says so.

## What it cannot say

- ORDINARY HALOS AGAIN is what standard cosmology forecasts. It is also what the framework's cold field would give if it falls in as halos do. It does not choose between them, and it is no success of the law.
- One simulation, one moment (redshift 0.19 for a sky at 0.02 to 0.11).

Termination line: WFI4; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
