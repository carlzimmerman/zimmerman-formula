# RBS1 result: companions of lone red galaxies do move faster than those of lone blue ones of the same star mass

2026-12-22. Criteria 922493e47f (alone, first), programs and known answers ab8ecec4cc (before any speed was read), addendum A1 f3ded16ca7 (alone), `DEPARTURES.md` D1 to D5. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**In plain words.** Light bending had said that red galaxies need far more mass than their stars under the law and blue ones need nothing extra. Speeds of companions in DESI say the same, with another effect, measured redshifts and far more sky. So the gap is real mass, not a fault of the lensing. Lone blue galaxies fit the law on their stars alone. Lone red ones need 2.3 to 3 times their stars. Whether that is more than their gas can supply is not settled: the answer sits on the line.

## Words

| | canonical | alt |
|---|---|---|
| **Frozen word on X = N red / N blue** (line 2.0) | **NOT SETTLED** [FRAGILE], a hair below CONFIRMED | **GAP CONFIRMED BY SPEEDS** [FRAGILE], a hair above |
| X | 2.54 [2.01, 3.37] | 2.56 [2.01, 3.39] |
| star masses needed, red | 2.68 [2.39, 3.10] | 2.25 [2.00, 2.60] |
| star masses needed, blue | 1.05 [0.83, 1.34] | 0.88 [0.69, 1.12] |
| Level of the red ones against what they hold (2.3) | NOT SETTLED | NOT SETTLED |
| Lensing, lonelier half of the red ones (RGX1) | 2.75 [1.81, 3.99] | 2.40 [1.54, 3.48] |
| Fall of the speeds with distance, law or halo (A1) | CANNOT TELL | CANNOT TELL |

Brackets are 2.5 to 97.5 per cent. 11,251 red and 3,588 blue lone hosts of log star mass 10.9 to 11.3, z 0.02 to 0.16; 8,105 and 1,579 companions at 30 to 300 kpc. For a typical host the spread along the line of sight is about 174 km/s round red ones and 133 round blue ones.

## What is firm and what is not

- **Firm: red and blue differ.** X = 1 is excluded in every row run, by about 7 errors in the main one. With colour labels shuffled X stays between 0.8 and 1.27 (200 draws, none reaches the real one).
- **Firm: a second program, written blind, gets the same numbers:** N red 2.73 / 2.30, N blue 1.06 / 0.88, X 2.59 / 2.60. It reads CONFIRMED on both footings, by 0.02 and 0.03. The two words differ on canonical only because the end of X lies on the line.
- **Not settled: more than known baryons allow?** 2.0 comes from 2.3 star masses for red ones (stars, and hot gas at the upper end of HGR1) over 1.15 for blue ones. Of the 14 stress rows that count, four read CONFIRMED and ten NOT SETTLED, on both footings. Star masses are the strongest lever: red ones 0.15 dex heavier give X 1.8, blue ones 0.2 dex lighter 1.6. An error of 0.11 dex between the colours is enough.
- **The levels lean on the orbits.** N red runs from 1.45 to 4.45 / 1.21 to 3.77 over the envelope (orbits radial or tangential, slope, two-body force), N blue from 0.62 to 1.69 / 0.52 to 1.42. "Blue fits on its stars alone" is the central value, not a proof.
- **Post hoc: the companions thin out faster farther out** than the single power law of the criteria. With the measured profile and no outside pull N red is 3.08 [2.72, 3.53] / 2.59 [2.29, 2.98], N blue 1.28 / 1.07, X 2.41 / 2.42 [1.87, 3.18]: NOT SETTLED on both. An outside pull of 0.008 a0 would raise the need to 3.9 / 3.4.

## Surroundings

- Hosts that are only the brightest within 1 Mpc, not alone: N red 4.24 / 3.57, blue 1.43 / 1.20, X 2.96 / 2.98 [2.37, 3.70]. In lensing all red ones need 4.17 / 3.63 (RGX1). Company raises the need of the red ones here as there.
- Lone hosts in crowded or empty regions at 1 to 4 Mpc need the same (2.89 against 2.75 canonical). So it is close company that matters, not the wider region.
- Hosts of log 10.6 to 10.9: N red 2.45 / 2.05, blue 1.58 / 1.32, X 1.55 [1.20, 2.03].

## Do the speeds fall like in a halo? (addendum A1)

Red speeds fall by about a quarter from 40 to 400 kpc. At first sight that speaks against the law, which keeps speeds level. It does not: with the measured number profile the law forecasts a fall too. Chi-square for ten rings, two free numbers each, canonical: red, law 6.7, halo 9.9; blue, law 19.9, halo 23.3. Difference both colours -6.7 / -6.5, inside the +-9 of CANNOT TELL; variants run from -10.6 to +4.9.
The twins say why: with these errors a true halo would be recognised in about 3 per cent of tries. The halo masses that fit are 5e12 (red) and 2.5e12 Msun (blue), ordinary values for standard cosmology.

## What it means

- For form B: the red-blue gap can no longer be put down to lensing or photometric redshifts. Lone red galaxies need one to two star masses of something beyond their stars. Hot gas of that amount is not excluded round lone ones; round crowded ones CGL1 finds too little on canonical unless it stops early, and cannot tell on alt. Nothing on record in form B makes colour matter at fixed baryons.
- For standard cosmology a gap of this kind is expected (red galaxies sit in heavier halos). This result does not favour the law.

## Limits

- Not new in kind: faster satellites round red centrals are known from SDSS. The reading in star masses under the law, the lone sample and the join with the lensing are ours. The older papers were named from memory, not reread.
- Neighbours falling in are not a flat floor. Taking the floor's shape from 500 to 1000 kpc gives X 3.04 / 3.06.
- With hosts moved by 6000 km/s the blue sample still shows a share of 0.06 +- 0.02 of false companions; it passes the line of 3 errors but is not clean.
- Different orbits for red and blue companions (beta apart by 0.3) would move X between 2.05 and 3.14. The companions of red hosts are themselves redder, so this is possible.
- Addendum A1 and the profile run were not repeated by the second program.

**Files.** `rbs1_lib.py`, `rbs1_core.py` (sample, fit, law), `rbs1_controls.py`, `rbs1.py`, `rbs1_shape.py` (A1), `rbs1_profile.py` (post hoc), `blind_repeat/`. Data: DESI DR1 BGS group catalogue v1.0, CC BY 4.0; its groups and halo masses are not used.

Termination line: RBS1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
