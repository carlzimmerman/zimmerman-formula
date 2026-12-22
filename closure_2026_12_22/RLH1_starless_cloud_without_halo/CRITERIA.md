# RLH1: can the law hold a starless hydrogen cloud with no halo at all? (rules written before any program is run)

**Why.** Five hydrogen clouds without stars are now described as "starless dark halos": gas that sits in a small cold halo which never made stars. The cleanest is J1351+0039 (isolated, seen by two telescopes, arXiv:2612.06403 and 2609.29852). Its authors rule out gas held by its own weight because they count the hydrogen they see (5e5 Msun). Under our law two things change: weak pulls are much stronger, and the gas that counts is all of it. Gas this thin is about 98 per cent ionised and does not show up in hydrogen maps. Nobody seems to have worked this out: arXiv lists 13 papers on such clouds and none with a law of this kind (searched 2026-12-22). It bears on three things in our own record: SCL1 (this cloud lies +0.46 dex above the law if only its hydrogen counts), prediction P20 of September ("no starless dark clumps"), and the rule by hand that thin gas does not feed the law (OVL1, TGC1).

**Hand estimates made before these rules (not blind).** For gas at 1.6e4 K the law gives a total gas mass near 8e7 Msun and a flat speed near 31 km/s (their halo fit: 30.3). Rough columns came out about half to a third of what is needed at the centre, the width of the hydrogen patch 1.2 to 1.8 kpc against about 1.1 +- 0.3, the line width about 24 km/s against 30.7 +- 2.7. A cloud whose gas cools when squeezed should be unstable under this law, on about 0.3 Gyr. My guess before running: H STRAINED 0.45, HOLDS 0.35, FAILS 0.20; S SHORT-LIVED 0.7.

## The model (one free number: the density at the centre)

- Round cloud at rest: dP/dr = - rho g, P = rho k T / (0.6 m_p), hydrogen share 0.752.
- Temperature follows density as in the papers' own model: Table A1 of Benitez-Llambay et al. 2017 (arXiv:1609.01301), all 41 rows, through a smooth curve.
- Neutral share from Rahmati et al. 2013 (arXiv:1210.7808): their self-shielding fit, recombination and collision formulas. Ultraviolet background Haardt & Madau 2001 (8.34e-14 per s, shielding density 1.1e-3 per cm^3), as in the paper on this cloud. Which of their two shielding fits (equation 14, or the z = 0 row of Table A2) is used is settled by check K1, before the law is run.
- Pull: form B on one body, g = g_N (1/2 + sqrt(1/4 + a0/g_N)), g_N = G M(<r)/r^2, M = all the gas above the cosmic mean. No halo, no outside pull. Canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, never pooled.
- Edge: where the density has fallen to the cosmic mean, 10^-6.7 per cm^3.

## The data (J1351+0039)

VLA inner ring (0 to 26.3 arcsec, beam 52.65 arcsec): (1.72 +- 0.35)e19 per cm^2. FAST inner ring (0 to 1.0 arcmin, beam 2.9 arcmin): (3.52 +- 0.43)e18. FAST flux 0.160 +- 0.015 Jy km/s. FAST line width 30.7 +- 2.7 km/s (thermal only in the model: 2.355 sqrt(k T / m_H), T weighted by hydrogen mass). Distance 3.6 +- 0.7 Mpc, fitted with that prior. Second measurement for the FRAGILE test: flux 0.147 +- 0.010, width 27.6 +- 2.0.

## Words, one per footing

| word | rule |
|---|---|
| **H** HOLDS / STRAINED / FAILS | best chi^2 over density and distance, 5 terms less 2 free = 3: p at least 0.05 / between / below 0.003 |
| **S** LASTS / FADES / SHORT-LIVED | time in which the fastest radial mode grows by e at the best fit: none or above 13.8 Gyr / between / below 1.4 Gyr. The gas answers a squeeze along its temperature curve where it cools quickly and adiabatically (5/3) where it cools slowly: exponent = (g_line + (5/3) s t) / (1 + s t), t = thermal energy / photoheating rate, s = growth rate, solved together. The limit "always on the curve" is reported beside it. |
| **T** | the densest cut n1 for which the cloud is still held (p at least 0.05) when gas thinner than n1 does not feed the law. Compared with TGC1's 5.4e-5 (web kept off) and 4e-4 to 6.6e-4 per cm^3 (cool gas round galaxies like ours kept thin). If H is not HOLDS, the largest n1 that keeps chi^2 within 4 of the best. |

FRAGILE is added to H if the second measurement, or either other ultraviolet background (HM12: 2.27e-14, 5.1e-4; FG09: 3.99e-14, 7.7e-4), changes the word.

**Like for like.** The same data and program with a cold halo (NFW, mass and concentration free, gas weightless as in the papers): chi^2 with 5 - 3 = 2. A cold halo has one free number more. Neutral gas alone as the source of the law is run once as the authors' own objection.

**A look, never a word.** The model has one free number, so it draws one line: hydrogen mass against central column, patch width and line width. Cloud-9 (its authors say it is being stripped) and the two clouds near M51 (one telescope, not resolved) are set beside that line. The temperature curve never goes below 8.7e3 K, so neither model can give a width below 20 km/s; Cloud-9's 17.3 +- 0.8 and 12 +- 1 km/s are outside both.

## Checks

- K1: with the authors' halo (7.49e9 Msun, concentration 5.72, 3.6 Mpc) the program must return their printed results: hydrogen mass 4.00e5, true central column 3.29e19, VLA ring 1.48e19, FAST ring 3.43e18, width 27.3, column 1e19 at 0.66 kpc and 1e18 at 1.5 kpc. Pass: each within their printed error or 25 per cent.
- K2: a 5e9 Msun halo with concentration 11.4 must hold about 3e7 Msun of gas, with a central column near 1e20 and 1e18 at 1.25 kpc. Pass: within a factor 2.
- K3: at one temperature and very weak pull the total mass must be 81 sigma^4 / (4 G a0) within 2 per cent and the density follow (1 + x^1.5)^-3 within 2 per cent.
- K4: the stability program must find the Bonnor-Ebert limit of Newton's one-temperature sphere, density contrast 14.04, within 1 per cent, and no growing mode for the law's one-temperature sphere.
- MUTATE: a0 times 4 must lower the total mass by about 4 and change the result.
- A second program, written from this page alone by another agent, before it sees mine.

If K1 fails, no word is given.

## What each outcome may be used to say

HOLDS and LASTS: the best "starless dark halo" does not need a halo. HOLDS and SHORT-LIVED: the law can hold it, but only as a passing stage, while a cold halo holds it for good. FAILS: the cloud needs more than the law on its own gas; P20 is then in trouble and the record says so. In no case: that dark halos are ruled out, or that the law is confirmed. A cold halo with two free numbers can fit this cloud; its authors have shown that.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
