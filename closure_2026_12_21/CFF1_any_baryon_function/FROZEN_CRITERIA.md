# CFF1 FROZEN CRITERIA: is there ANY rule "cold share = function of the cluster's baryons" that passes every cluster sample?

Written 2026-12-21, committed alone before any script of this lane exists and before any number of it is computed.

## Why

Form B's cluster rule holds cold dark energy = X_nat x retained baryons inside the fair-share radius R2. MIC1 and GDC1
(origin of this lane) leave it short on HSC and at the edge on KiDS-Legacy. Many repairs replace that constant by something
that depends on the cluster's baryon mass: gas lost to feedback, "the baryons that fell in", a share set by cluster counts, a
mass-dependent cap. GLC1 tested one-parameter power laws only. This lane tests all of them together: it leaves the function free.

If no function passes, every rule of this kind is closed at once, whatever its physics. If one passes, its shape is the target.

## Disclosure (not blind)

Known: SBC1, GLC1-3, K2S1, CAG1-6, MIC1, GDC1. GLC1 already found that eFEDS and XXL ask for different shares (4.5 sigma) at
similar gas mass. Hand estimate before any run: no function passes with eFEDS in; one may pass without eFEDS, and it would be a
bump near 3e13 solar masses of baryons rather than a trend.

## The function

- cold(cluster) = lambda(x) x the record's cold dark energy, layout unchanged; x = lg of the baryons inside the record's own R2,
  from the record's own code on every sample.
- lambda is piecewise linear on nodes every 0.2 dex from 12.2 to 14.6 (13 free numbers), constant outside.
- lambda = 1 everywhere is the record.

## Inputs

Stars: measured per cluster (SBC1's primary rule). Gas: eRASS1 catalogue x 10^0.005, slope 2.777, for KiDS and HSC (GDC1 and
GS4 support it); each pointed sample its own. Shear: KiDS-Legacy. Both h; footings agree on this path and are printed, never pooled.

## Lines (each sample's own registered line)

| sample | lines |
|---|---|
| KiDS-Legacy | 15 keys, abs Z <= 2 |
| HSC | outer level, 0.5-1.4 Mpc level, shape, abs Z <= 2 |
| LoCuSS, CCCP, CLASH, XXL, SPT | level, abs Z <= 2 |
| eFEDS | 2e14 and 5e13, abs Z <= 2 |
| X-COP | abs mean <= 0.05 dex (scored as mean / 0.025) |

t* = the smallest possible value of the largest abs score over all lines and both h, over all allowed lambda.

## Words

| class of functions | word if t* <= 2 | word if t* > 2 |
|---|---|---|
| A: any, lambda >= 0 | A FUNCTION EXISTS | **NO FUNCTION OF THE BARYONS PASSES** |
| B: only adds, lambda >= 1 | (reported) | (reported) |
| C: only adds and never rises with mass (gas loss, counts) | (reported) | (reported) |

Then, for A and for C: t* with each sample left out in turn, and the smallest set of samples whose removal gives t* <= 2.

[FRAGILE] if the class A word changes with: KiDS-1000 for KiDS-Legacy; GDC1's calibrated gas for the catalogue's; HSC gas scaled
by its own deep-to-catalogue ratio (-0.092 dex, GPC1); nodes every 0.4 dex.

## Reported, no word

1. For each sample alone: the constant lambda it asks for, with its error, and its median x. This needs no function.
2. Pairs of samples within 0.2 dex in x whose lambda differ by more than 2 sigma: the conflicts in the data themselves.
3. The best smooth function (class C) and what it still fails.

## Checks

- KA1: lambda = 1 returns MIC1's S1_G0 KiDS cells to 0.02 in Z, MIC1's HSC levels to 0.0005 dex, SBC1's stored levels for the five
  pointed samples to 0.001 dex, for eFEDS to 0.002 and for X-COP to 0.003.
- KA2: the fast evaluator (per-cluster interpolation, linear response for KiDS) is re-run through the real graders at the class A
  and class C solutions: every score within 0.10. If not, iterate from the direct run; if still not, the word is NOT EVALUABLE.
- KP (plant): data replaced by the model at a planted lambda (2.0 at 12.2 falling linearly to 1.0 at 14.0) must give t* <= 0.1.
- MUTATE: the same plant with XXL's data shifted by 0.5 dex must give t* > 2.

## Limits stated in advance

- "Passes" means the registered lines. With this many lines a true rule could miss one by chance, so chi-square over one number
  per independent sample is printed beside the word.
- A rule that uses something besides baryon mass (redshift, dynamical state, environment, total mass) is not covered. Samples
  could also be wrong; this lane cannot say which.
- Adopts nothing. Changes no gate word. kappa = 1/2, 5.41 and L* FITTED; cold dark energy is a gravitating field component, never a
  particle.
