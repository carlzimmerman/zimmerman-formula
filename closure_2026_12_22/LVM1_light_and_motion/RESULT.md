# LVM1 result: round lone galaxies, light feels the extra pull as strongly as moving companions do

2026-12-22. Criteria 91c33e47a7 (alone, first); programs, motion side and controls 153a516832 (before any signal round these hosts was read); `DEPARTURES.md` D1 to D4. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**In plain words.** Take lone galaxies. Measure how fast their small companions move, and work out the extra pull. Then ask how much that pull bends the light of galaxies far behind. If light felt only the ordinary Newtonian pull, the share f would be 0; if it felt the whole extra pull, 1. We find 0.96 +- 0.11, and a second program, written blind, 1.01 +- 0.11. Star masses and the amount of gas drop out, because both sides see the same pull whatever makes it.

## Words

| | canonical | alt |
|---|---|---|
| **Frozen word** | **LIGHT FEELS IT TOO** [FRAGILE] | **LIGHT FEELS IT TOO** [FRAGILE] |
| f, both colours | 0.96 +- 0.11 | 0.97 +- 0.11 |
| f, red (5,136 hosts) / blue (1,804) | 0.89 +- 0.12 / 1.24 +- 0.25 | 0.91 +- 0.12 / 1.24 +- 0.24 |
| **blind second program** | **1.01 +- 0.11, same word** [FRAGILE] | **1.02 +- 0.11, same word** [FRAGILE] |
| star masses N, red: from speeds / from light | 3.08 [2.72, 3.53] / 2.63 [1.58, 3.99] | 2.59 / 2.24 |
| star masses N, blue: from speeds / from light | 1.28 [1.05, 1.59] / 1.62 [0.60, 3.17] | 1.07 / 1.41 |

Signal at 60 to 100, 100 to 160, 160 to 250 kpc in Msun/pc^2, canonical: red 50.6 +- 8.2, 36.0 +- 4.3, 14.6 +- 4.0 against 58.5, 33.6, 20.5 for f = 1 and 18.4, 7.0, 2.8 for f = 0; blue 21.8 +- 11.3, 32.0 +- 7.4, 17.0 +- 4.1 against 35.3, 20.8, 12.8 and 7.7, 2.9, 1.2.

## How firm

- **Firm: light feels far more than Newton's pull of the same matter.** f = 0 is out by about 9 errors.
- **The size is known to about 20 per cent, not 11.** How the speeds are turned into a pull matters as much as the shear error: orbits +-0.25 give 0.89 to 1.05, the two-body force of the law 0.82, counting pairs instead of hosts 0.79, one number slope 1.01.
- **Rows that change the word.** Hosts below redshift 0.16, the only range where both sides really overlap: 0.75 +- 0.17 / 0.77 +- 0.16, CANNOT TELL (blind 0.82 +- 0.18, the same). Pairs weighted: LIGHT FEELS LESS on canonical only (0.79 +- 0.10); the blind program gets 0.85 and does not change.
- **Red and blue** were joined without asking whether they agree. They are 1.3 errors apart here, 2.0 in the blind program (post hoc). Above redshift 0.16 it is 1.9 here and about 3.3 there. A low red and a high blue average to 1; watch this.
- **Hosts on the two sides are not the same.** Speeds come only from hosts with a companion, light from all. For light hosts with a companion f is 1.14 +- 0.24, without 0.84 +- 0.10 (post hoc; 1.45 +- 0.26 and 1.54 +- 0.38 in the narrower frozen row, here and blind). The better matched sample still agrees with 1.
- **Hosts that are not alone give less: 0.71 +- 0.06 / 0.74 +- 0.06** (brightest within 1 Mpc; reported, no word). There the speeds call for more than the light shows. Speeds in company are easily raised by neighbours and by galaxies that are not the true centre, a known effect elsewhere, but it was not tested here. Lone hosts are the clean case.

## Known answers and twins
All pass. The law's shear planted source by source gives f 1.002 and 1.003; cross shear p 0.65 and 0.39; star masses moved by 0.15 dex on both sides move f by less than 0.002. Truth f = 1 reads LIGHT FEELS IT TOO in 96 per cent of tries, truth f = 0 reads LIGHT FEELS LESS in all.

## What it means
- **For the search for a theory:** at 60 to 250 kpc the extra pull is a pull on light as well as on matter. A law that only changes how matter moves, with light following the ordinary matter alone (ARA4's case), is out at galaxy scale by this route too. Any equation must give light at least about 0.6 of the extra pull, the lowest 2-error end of the rows on the full sample.
- **For form B:** it assumes f = 1, and that agrees.
- **It does not favour the law.** An ordinary halo gives f = 1 as well; read that way light sees 0.90 +- 0.08 of the halo that the speeds ask for (shear error only).
- RBS1's red and blue needs now have a third leg on the same rule of selection: lensing gives 2.6 and 1.6 star masses with wide errors.

## Limits
- Speeds: z 0.02 to 0.16 over all of DESI. Light: z 0.05 to 0.25 on KiDS-Legacy north. Same rule, mostly different galaxies.
- Scatter in star mass and the companions' own mass would push f up by some hundredths to about a tenth (the blind reader's estimate); wrong centres would push it down.
- The three rings fit only fairly: chi-square for 2 is 3.3 (red) and 5.5 (blue).
- Lensing against satellite speeds is an old test; new here are the share f, the lone sample and one rule for both sides.
- The blind agent had seen this lane's commit title (host counts, power), no signal. Its host count is 12 per cent lower, cause not traced. It was handed N from the speeds, so the motion side has one program (RBS1's, itself repeated blind with a simpler profile).

**Files.** `lvm1_motion.py`, `lvm1_light.py`, `lvm1_grade.py` (controls, real), `lvm1_after.py` and `lvm1_colours.py` (post hoc), outputs, `blind_repeat/`. Data outside git: `_external_data/lvm1/`, `_external_data/fsk1/`, `_external_data/rbs1/`.

Termination line: LVM1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
