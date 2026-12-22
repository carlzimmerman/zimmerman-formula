# OBS premises, written before any program ran

2026-12-22. Not blind. Published answers (MSW 1998, Barnes 2018, Sorini 2024) had been read, and three numbers had been
worked out by hand: the disc limit below falls at kappa of about 0.14 and, with other rounding, 0.31; the law's region
around a galaxy only vanishes at about 75,000 times the measured vacuum energy. All count as numbers tried.

## In plain words
1. The vacuum energy differs from region to region. Before anyone looks, all small positive values are equally likely
   (flat prior in rho_vac). Negative values are left out: kappa has no meaning there. This is new physics with no support of its own.
2. a0 is one constant, the same in every region. Its size is taken from galaxies: 8.54e-11 m/s^2 (LCK3, 0.456 canonical or
   0.377 alt; one a0). It is NOT explained. So kappa = a0/(c sqrt(G rho)) spreads only because rho does.
3. The early universe is the same everywhere: ordinary matter, the cold part at 5.41 times it, the same ripples. Growth is the usual one.
4. An observer is a random one. Weight per unit of matter (fixed comoving mass), main choice.
5. Canonical: rho = vacuum density. Alt: rho = critical density at the time the observer looks, so alt needs a time: 5 Gyr after the stars formed.

## Inputs
Shares 0.685 / 0.315, H0 67.4, ordinary matter 0.315/6.41, sigma8 0.811, n 0.965, Eisenstein-Hu smooth transfer function.
Spherical collapse threshold and growth solved for every vacuum density; Sheth-Tormen mass function (Press-Schechter as check).

## Weightings, all to be reported, none picked afterwards
- C10, C11, C12: matter that ever ends in halos above 1e10, 1e11, 1e12 Msun. **C12 is the classical main case** (Milky Way size). C11PS: Press-Schechter.
- S-law: stars ever formed; efficiency depends on galaxy mass alone. That is what the law gives, since the well is (G M a0)^(1/4).
- S-usual: stars ever formed; efficiency depends on the halo's circular speed (usual wells).
- D1: S-law, but only stars in discs whose Newtonian pull at 2.2 scale lengths is below a0 (Milgrom's stability limit, near Freeman's limit).
- D2: the same with the stricter bar limit of Efstathiou, Lake and Negroponte, 0.15 a0.
- PATCH: S-law with a 5 Gyr delay, counted inside the causal patch instead of per mass.
Efficiency shape 2 e/((M/M1)^-1.3 + M/M1), M1 = 10^11.8, e = 0.35 (only its shape matters). Spin 0.035, scatter 0.5 in ln.
Disc mass = efficiency x ordinary matter in the halo.

## Variant: vacuum fixed, a0 varies
Same model, priors flat in a0, in ln a0, in a0^2. Question: is there a limit at both ends?

## Checks fixed beforehand
MSW Table 1 to 1.2 per cent, MSW Table 3 (h 0.5, 0.7) to 15 per cent, Barnes's medians (59 per mass, 0.34 patch) within a factor of 3,
growth and threshold limit 1.629, star formation history of the real sky (peak z 1 to 3, within a factor 2 at z = 0).

## Words
PROBABLE RANGE if the distribution can be normalised and the checks pass. "The measured kappa is not surprising" only if at least
2.5 per cent of observers see a kappa as high or higher (two-sided 5 per cent). This can never give 1/2: any a0 would do as well.

---
## Added 2026-12-22, after the first full run
1. The Barnes check failed for the causal patch: 0.067 against 0.34 (the count per mass passed, 53.5 against 59). Their page says why:
   they keep only 0.01 to 300 times the measured value. The check now makes the same cut. The main results keep the full range. First output kept as obs_run1.out.
2. Added after seeing results, so post hoc: discs in Milky Way size halos only (D1-12), the causal patch on alt with other delays, and a second method (obs2.py).
