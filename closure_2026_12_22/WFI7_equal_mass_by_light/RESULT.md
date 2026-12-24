# WFI7 result: light round lone galaxies is bent about 0.65 times as hard as round simulated ones of equal star mass, the same on two skies. The frozen word goes to the law on plain stars, but it is no win for the law

**Note, 2026-12-24 (lane CIG2, `../../closure_2026_12_24/CIG2_light_on_weighed_stars/RESULT.md`).** The gap between red (2.4 star masses) and blue (1.0) in this page rests on the old star masses. On stars weighed by their motions, with the known gas, both colours fit one law (red less blue +0.01 +- 0.06 dex in light). No word of this page changes.

2026-12-22. Criteria dbfc133dd7 (alone), addenda A1 5c6097ce26 and A2 e41e24a8fc (alone), checks 9f9b8abca3 and 7dbb6c3131, all before the readings they concern. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled. "Cold" means cold dark energy, never a particle.

## Words

| | KiDS (first word, sky partly read before) | DECADE (new sky, **final word**) |
|---|---|---|
| all galaxies, canonical | LIGHT SAYS THE LAW ON PLAIN STARS, FRAGILE (7 of 15 rows give NEITHER) | **LIGHT SAYS THE LAW ON PLAIN STARS** at 1.95 star masses, no row of 18 changes it |
| all galaxies, alt | NEITHER, FRAGILE (8 of 15 rows give the law) | **LIGHT SAYS THE LAW ON PLAIN STARS** at 1.65, no row of 18 |
| blue against red | BLUE PULLS LESS IN LIGHT TOO, FRAGILE (7 of 15) | **CANNOT TELL**, FRAGILE (1 of 18) |

LIGHT SAYS ORDINARY HALOS comes up in no row on either sky. Before the readings I gave that word 0.65 and the law below 0.01; I was wrong.

## Numbers

Signal over the signal of UniverseMachine's lone galaxies of equal star mass, 60 to 300 kpc:

| log star mass | 10.6 to 10.9 | 10.9 to 11.2 | 11.2 to 11.7 | f_light (mean) | trend per dex | blue over red |
|---|---|---|---|---|---|---|
| KiDS, 27,766 lenses | 0.62 +- 0.09 | 0.74 +- 0.07 | 0.60 +- 0.03 | **0.654 +- 0.047** | -0.19 +- 0.14 | 0.69 +- 0.10 |
| DECADE, 33,628 lenses | 0.81 +- 0.13 | 0.64 +- 0.06 | 0.52 +- 0.04 | **0.656 +- 0.064** | -0.46 +- 0.21 | 0.73 +- 0.13 |
| joined (own errors) | 0.68 +- 0.08 | 0.69 +- 0.05 | 0.57 +- 0.02 | 0.655 +- 0.030 | -0.27 +- 0.12 | 0.71 +- 0.08 |
| star masses the law needs, canonical: KiDS / DECADE | 1.1 / 1.8 | 2.2 / 1.7 | 3.4 / 2.7 | | | |
| the same, alt | 0.9 / 1.6 | 1.9 / 1.5 | 3.0 / 2.3 | | | |

- Chi-square for 3: simulated halos 38.4 and 46.9; law 11.2 (canonical) and 11.5 (alt) on KiDS, 1.9 and 2.0 on DECADE. Shape, 6 degrees each: 2.3, 2.8, 0.7 on KiDS, 4.9, 6.4, 3.9 on DECADE.
- Halo mass, blue over red: -0.40 dex [-0.54, -0.28] on KiDS, -0.33 [-0.52, -0.18] on DECADE. Published light says -0.35 +- 0.07 (Mandelbaum et al. 2016), companions' speeds -0.46 (WFI2). **Light and motion agree on the colours.**
- KiDS sky that no lane had read, 3,677 lenses: 0.59 +- 0.12, colours CANNOT TELL. KiDS sky fresh this morning: 0.68 +- 0.07.

## Why this is no win for the law

All of this was worked out after the readings (`wfi7_rival.py`).

1. **The contest was uneven.** The law had one free number, its star masses; the simulated halos had none. Given one, halos 0.15 to 0.5 dex lighter than the simulation's fit as well or better:

| both skies | lighter halos, one number per class | the law, one per class (canonical / alt) | the law, one star mass for all |
|---|---|---|---|
| shape to 300 kpc | 26 for 39 | 40 / 38 for 39 | 59 / 59 for 41 |
| shape to 1 Mpc (the law is cut there by our choice) | 51 for 63 | 101 / 98 for 63 | 180 / 181 for 65 |

2. **Blue against red.** At equal star mass a law fed by plain stars gives one signal for both. Joined, red and blue together, it fails: 26.5 for 5, chance 7e-5 (alt 26.8). It needs 2.4 star masses for red and 1.0 for blue (alt 2.0 and 0.8). KiDS carries this; DECADE alone allows it (7.3 for 5).
3. **Heavy galaxies** need 2.7 to 3.4 star masses (canonical), more than plain stars can give.
4. **Speeds.** The same law needs 4.0 / 4.4 / 5.0 star masses at the least for companions' speeds (WFI10).

So light alone does not choose between the law and lighter halos, and the colours count against the law.

## What the low signal is

**It is not special to lone galaxies, nor to our shear program** (post hoc, `wfi7_all.py`, `wfi7_outside.py`):
- All DESI galaxies of the three classes on KiDS: 0.75, 0.77, 0.62 of the simulation.
- Published light bending of DESI's bright galaxies (Heydenreich et al. 2025) over the same simulation at equal number (brightest on the sky against heaviest in stars there): KiDS 0.78 +- 0.04, DES 0.84 +- 0.05, HSC 0.79 +- 0.02 at redshift 0.1 to 0.2; 0.72, 0.82, 0.79 at 0.2 to 0.3.
- Our program gives those published signals back: 1.02, 0.95, 1.01 (+- 0.04 to 0.06) and 1.06, 0.93, 0.96. With measured redshifts only it reads 0.74 to 0.95 of them, since crowded places lack redshifts; that check needs all targets.
- UniverseMachine's authors say its light bending is 10 to 30 per cent too strong (Behroozi et al. 2019). In print this is "lensing is low". Our 35 per cent is somewhat more.

**The conflict stays open:** light 0.65, companions' speeds 0.93 to 1.0 (WFI2, WFI4), on the same simulation. Any theory in which light and matter feel one pull must give one answer. WFI10 (`../WFI10_one_halo_for_all`) tried one halo mass for light, speeds and numbers: NO ONE HALO FITS. DECADE now repeats the light it used.

## What could lower the signal by one common factor

| | how much |
|---|---|
| shear calibration | 1 to 3 per cent in each survey's own account; the check against published signals allows about 5 to 7; two surveys with different shape programs agree here to 0.00 +- 0.07 |
| source redshifts | KiDS 3 per cent (0.64 with sources behind z + 0.3). DECADE has only bin means: 0.013 in f between two shapes, **but its near bins read 0.50 +- 0.08 and its far bins 0.77 +- 0.06, 2.8 errors apart** |
| galaxies near the lens taken for sources | none on KiDS; up to 35 per cent in one bin and ring on DECADE, repaired by A2, worth 0.02 in f |
| shapes of such galaxies pointing at the lens | not corrected; no such pointing found in clusters (Sifon et al. 2015); a few per cent at most, inner ring only |
| the lens's own light hiding or bending source shapes | 4 to 9 per cent of sources missing in the inner rings; without 60 to 95 kpc f is 0.63 and 0.64 |
| **the simulation:** its star masses against halo mass | 0.2 dex more scatter gives 0.71; sky area 0.63 to 0.67; gas pushed out could take up to 16 per cent; one simulation only |

None of these alone brings 0.65 to 1.

## Largest doubt

The yardstick. Everything is measured against one simulation whose light bending is known to be too strong, so 0.65 says as much about it as about the sky. Within the sky, it is DECADE's near bins against its far bins; the word is the same for the far bins alone (f 0.77), but the size is not settled better than 0.6 to 0.8.

## Checks

KiDS: planted signal 1.000, 1.000, 0.998; cross shear +0.05 +- 0.04; random points as lenses 0.001 +- 0.009, word NEITHER, as it must. DECADE: 1.000, 1.001, 1.002; +0.08 +- 0.05; 0.002 +- 0.011. **DECADE failed check (d)** (extra sources round heavy red galaxies). A2, written before the reading, repairs it and makes any word that hangs on the repair NOT EVALUABLE; none does (without it 0.635, same words). After the restart of the machine the KiDS reading was run again: every digit the same. Mishaps: `DEPARTURES.md`.

## Not done

No second program by another hand. DECADE is read on 324 of about 1,020 blocks of sky; a full reading would cut the noise by about a third and is a repeat. The authors' own source redshifts for DECADE (arXiv 2502.17675, public release; size not known to us) are not on disk and would settle the near bins.

Links: [Mandelbaum et al. 2016](https://arxiv.org/abs/1509.06762), [Heydenreich et al. 2025](https://arxiv.org/abs/2506.21677), [Behroozi et al. 2019](https://arxiv.org/abs/1806.07893), [Leauthaud et al. 2017](http://ui.adsabs.harvard.edu/abs/2017MNRAS.467.3024L/abstract), [Sifon et al. 2015](https://arxiv.org/abs/1406.5196). Sifon and Leauthaud read as abstracts only. The published record is in `../WFI8_published_record`.

Files: `wfi7_kids_real.out`, `wfi7_new_real.out` (readings); `wfi7_*_forecast.out`, `_checks.out`, `_mutate.out`; `wfi7_new_excess.out`, `_extra.out`, `_repair.out`; post hoc `wfi7_rival.out`, `wfi7_all.out`, `wfi7_outside.out`.

## Addendum, 23 December 2026 (WFI21: DECADE read again with its own source distances and all of its sky)

`../WFI21_decade_light_own_distances/RESULT.md`. f_light on DECADE is 0.628 +- 0.051 with 47,345 lenses, where this page has 0.656 +- 0.064 with 33,628; the words are the same. The stretched DES Y3 distances used here move it by 0.004 only, so they were not why the near bins read low; those still do (0.50 against 0.73), and the new sky alone cannot say whether that is real. This page also used the north's shear bias in the south, worth less than 0.01. Quote WFI21's number for DECADE.

Termination line: WFI7; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**Note, 2026-12-23 ([OLR1](../../closure_2026_12_23/OLR1_outer_light_again/RESULT.md)).** The rule for lone galaxies hid some light beyond 300 kpc. With that repaired: the shape to 1 Mpc reads 45 for 63 for halos (51 here) and 97 / 94 for the law (101 / 98). It had no vote.
