# DSC2 ADDENDUM A1: line and spread together, the error of star masses free

Written 2026-12-22 after the frozen run, committed alone before the program for it exists. It does not change the frozen word (CANNOT TELL, FRAGILE, both footings). INFORMATION ONLY.

## Why

The frozen word hangs on the assumed error e of a single star mass (`dsc2_after_choices.out`): e = 0.06 favours the law, e = 0.16 the halos. But the discs limit e themselves: errors in star mass also spread the galaxies about the line, and the spread is measured. Halos add spread of their own, because galaxies of one star mass live in halos of different mass and concentration.

## Known before writing

The frozen run and its after-the-fact checks. The measured spreads (robust, in log speed): 0.15 at 10^8.6 falling to 0.04 to 0.05 above 10^10.1. Steepness of speed with star mass in the giants: law 0.20 to 0.23, lensing halos up to 0.40. So I expect this to favour the law; no predicted spread of any halo model has been computed. From the literature: ordinary halos give a somewhat larger spread than observed (Di Cintio & Lelli 2016, Desmond 2017).

## Measure

e is free between 0.04 and 0.20 dex, one number per model. For each step of mass:
- **line:** as frozen, with that e;
- **smallest spread the model allows, s_min(e):** by drawing galaxies. True star mass behind the measured one (as frozen); for halos the halo mass from its distribution at that star mass (the recipe's own scatter, 0.15 dex, Behroozi 0.218, weighted by halo counts; count and lensing as Moster) and concentration scatter 0.11 dex; listed errors of width and distance; tilt error 2 deg. Same robust spread as for the data.
- Unknown extra spread is always allowed: a model pays ((s_min - s)/error)^2 only where s_min exceeds the measured spread s. Error 1.17 s/sqrt(n) and 0.003 in quadrature.

C = least over e of (line chi^2 + spread penalty). G = C(halos) - C(law).

**Made-up samples**, 40 per truth, drawn galaxy by galaxy in the same way at that model's best e, with extra spread up to the measured one, common errors drawn. Same limits as frozen: LAW NEARER if G > 10 and above 97.5 per cent of samples with those halos true; HALO NEARER if G < -10 and below 97.5 per cent of those with the law true; else CANNOT TELL.

## Words

**SPREAD AND LINE FAVOUR THE LAW** if LAW NEARER than all four; **FAVOUR HALOS** if at least one HALO NEARER; else **STILL CANNOT TELL**.

FRAGILE if one of these gives another word: w1 halo scatter halved (0.075, 0.109: discs may be a tidier subset); w2 no concentration scatter; w3 tilt error 0; w4 tilt error 4 deg; w5 only above 10^9.5; w6 SDSS star masses (McGaugh); w7 ring at 0.7 of the radius; w8 error of the spread doubled.

The weak point, named now: if discs with gas sit in a narrow choice of halos, their spread is smaller than the recipe's. w1 tests that only in part. A lead of the law here is a lead over these recipes, not over halos as such.
