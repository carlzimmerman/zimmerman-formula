**Kappa from the DR4 Milky Way curve, best (68 %) at the central baryons: canonical RM-v 0.580 (0.495 to 0.678), L1 0.580 (0.493 to 0.680), L2 0.545 (0.462 to 0.639); alt RM-v 0.483 (0.410 to 0.561), L1 0.480 (0.408 to 0.563), L2 0.453 (0.383 to 0.529). KAP1's word does not change.**

# SHO36: the Milky Way curve read with the law itself

Post hoc, information only. No sealed number, label, decision or word is changed. Kappa = 1/2 is fitted. Footings are never pooled.
RM-v = baryons plus a round cloud (what KAP1 used). L1 = the algebraic law on the in-plane Newtonian field. L2 = the full field in the disc's true geometry.
Curve: 39 DR4 bins, 6.2 to 26.7 kpc. Kernel: the one KAP1 used; the adopted law's own kernel is printed beside it. Script `sho36.py`, output `sho36.out`, tables `sho36_tables.json`.

## 1. The mislabelling is real and its size is as reported

RM-v over L1 at kappa = 1/2, canonical: +4.1 % at 5 kpc, +5.7 % at 8.1, +4.6 % at 12, +2.3 % at 20, +1.5 % at 26. Over L2: +5.9, +6.6, +4.8, +2.1, +1.2 %. Alt is within 0.6 points.
L2 agrees with the action's own solver (HLZ1) to 0.09 %. The offset was already in the record (CFG516 README lines 32 and 41); the decision's sentence is what is wrong.

## 2. Kappa

| footing | version | best | 68 % | 95 % | envelope over the five baryon rows | chi2 best / at 1/2 |
|---|---|---|---|---|---|---|
| canonical | RM-v | 0.580 | 0.495-0.678 | 0.420-0.786 | 0.466-0.736 | 7.0 / 7.9 |
| canonical | L1 | 0.580 | 0.493-0.680 | 0.415-0.792 | 0.454-0.752 | 11.8 / 12.6 |
| canonical | L2 | 0.545 | 0.462-0.639 | 0.389-0.745 | 0.430-0.701 | 14.0 / 14.3 |
| alt | RM-v | 0.483 | 0.410-0.561 | 0.348-0.651 | 0.386-0.609 | 7.0 / 7.1 |
| alt | L1 | 0.480 | 0.408-0.563 | 0.344-0.656 | 0.376-0.623 | 11.8 / 11.9 |
| alt | L2 | 0.453 | 0.383-0.529 | 0.322-0.617 | 0.356-0.581 | 14.0 / 14.4 |

**KAP1's word, by its own rule and grid: 1/2 and 0.551 stay inside on both footings, for every version and both kernels.** Adopted kernel: canonical 0.593 / 0.585 / 0.550, alt 0.490 / 0.485 / 0.455.

**That stability is not reassurance.** Each half of the curve on its own asks for a larger kappa with the law:

| footing | range | RM-v | L1 | L2 |
|---|---|---|---|---|
| canonical | inside 12 kpc | 0.575 (0.449-0.719) | 0.783 (0.635-0.947) | 0.803 (0.651-0.974) |
| canonical | outside 12 kpc | 0.550 (0.459-0.654) | 0.623 (0.524-0.734) | 0.615 (0.518-0.726) |
| alt | inside 12 kpc | 0.478 (0.372-0.596) | 0.648 (0.526-0.784) | 0.665 (0.539-0.807) |
| alt | outside 12 kpc | 0.458 (0.380-0.542) | 0.515 (0.434-0.608) | 0.510 (0.429-0.601) |

Inside 12 kpc, canonical, 1/2 falls just outside the envelope with the law (0.514 to 1.146 for L1; 0.525 to 1.185 for L2). On alt it stays inside.
The full range hides this because the fit has a shared 3 % error on the overall level. The best fit with the law moves the whole curve by 1.3 (L1) or 1.7 (L2) of that error, against 0.1 for RM-v; the shape then sets kappa.
Without that shared term the full range gives canonical 0.593 / 0.725 / 0.733 and alt 0.492 / 0.600 / 0.608 (68 % half-width about 0.025, too small because the real level error is left out). This check was added after the first run (DEPARTURES.md).

## 3. Stellar mass wanted at kappa = 1/2 (all bins; census on record 5.43 +- 0.57, in 1e10 solar masses)

| footing | RM-v | L1 | L2 |
|---|---|---|---|
| canonical | 5.55 (5.09-6.04), +0.2 sigma | 6.65 (6.08-7.24), +1.5 | 6.84 (6.28-7.43), +1.7 |
| alt | 5.35, -0.1 | 6.33, +1.1 | 6.54, +1.4 |

The census of 5.43 comes from a model that includes a halo. The star counts without one give 2.7 to 4.7 (MWH1). From the heaviest of those, 4.70 +- 0.47, L1 and L2 are 2.6 and 2.9 sigma away on canonical, 2.2 and 2.5 on alt; RM-v is 1.3 and 1.0 (disc shapes differ, so rough).

## 4. Which describes the curve better

RM-v, by chi2 4.8 (L1) and 7.0 (L2) with kappa free, on both footings; by 1.2 to 4.1 with the stars free inside the census; by 2.5 and 4.0 with the adopted kernel.
**None reaches the record's line of 9: no preference.** If the law were exactly true the expected difference is about 5 to 8 the other way with a spread of about 5, so the curve sits 2.2 (L1) and 2.7 (L2) sigma from that, 1.7 and 2.1 with the adopted kernel, and on top of what RM-v predicts. This holds the stars fixed.
The order depends on the errors: with random errors alone and no 2 % floor, the law fits better (chi2 182 and 168 against 224), and nothing fits well.
A chi2 near 7 for 39 bins means the adopted errors are generous. The fit cannot choose a definition; that is a matter of what the theory says.

## 5. Other results

AFFECTED.md lists them with file and line. Largest: gate row G12 on the halo-free star counts. Corner H2 would go from -9.0 / -5.0 to about -16 to -19 / -12 to -15 (line: -9), a preference for the predicted halo on both footings; H3 stays inside at about -7 to -9 / -5 to -7. With the adopted kernel: H2 -14 to -15 / -9 to -12, H3 -5 to -6 / -3 to -5. These are estimates; LFL1's scorer was not run.
On McMillan's baryons G12 stays level, and so do P2 and P5 of the DR4 score.

## 6. Checks

Pass: RM-v and L2 reproduce the sealed speeds and KAP1's stored scan exactly; a planted kappa of 0.60 comes back as 0.600 in all six cases; halo-free rows match MWH1's tables.
MUTATE (a0 made to follow kappa squared, stars halved): ten controls fail, exit 1, and no law kappa is read (`sho36_MUTATE.out`).
Lean is not needed: this is a numerical re-read with no theorem claimed. These are measured kappas, not derivations, so no trial is added to the route's count.

Never post: "the curve confirms kappa = 1/2", "RM-v is preferred", or an AFFECTED.md estimate as a regrade.
