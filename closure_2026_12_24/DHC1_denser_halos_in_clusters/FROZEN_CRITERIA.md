# DHC1 frozen criteria: do galaxies inside clusters have the denser halos that the calm-charge form asks for?

2026-12-24, on Carl's request for a new lane. Committed alone, before any program of this lane is in the repo and **before any dynamical mass or random speed has been set beside a galaxy's surroundings.** **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the threshold, eps, K, q and w_b are set by hand and not touched. Footings canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) are graded apart, never pooled. Cold dark energy, never a particle. No download.

## 1. Why

The law of meetings ([GWP14](../../closure_2026_12_23/GWP14_drag_and_breaking/FROZEN_CRITERIA.md), section 2) says that any calm charge that is hit at 900 km/s or faster breaks for good, at rest or not, whether the other charge is calm or free. A galaxy inside a cluster runs through the cluster's cold charge faster than that. Its halo then loses the push that holds it up and must fall together. GWP14 wrote this down as a prediction ("galaxies inside clusters have denser halos than lone galaxies of the same stars"), [the whole theory](../FTC2_the_whole_theory/THE_WHOLE_THEORY.md) lists it among the things that would break it (section 12), and [PAF1](../PAF1_prior_art_form_c/PRIOR_ART.md) collected published hints both ways. **Nobody has said how much denser, and nobody has looked.** This lane does both.

**Known before.** Rough forecasts (development, with nothing measured beside them): the mass inside the half-light radius goes up by 0.2 to 0.5 dex for the plain reading, by 0.07 dex for the kindest one. From memory, not looked up for this page: published work finds the relation between size, light and random speed nearly the same in clusters and outside, to some 0.02 dex. PAF1 names two papers that point against (Freundlich 2021, Bilek 2026) and one that points toward (Meneghetti 2020). So I expect the forecast to be missed.

## 2. The forecast

**A halo that breaks** (`dhc1_halo.c`). Round. Stars: a rigid sphere with Sersic index 4 and half-light radius Re. Calm charge at rest on the law out to r_out. Each charge breaks after a random time; then it feels gravity alone. Unbroken charge keeps the push (made by the calm charge inside it), and the drag of the law of meetings among calm charge. A broken charge starts from the speed it had, plus a sideways speed of s times the round speed at its place (the equations give none; real halos are never quite round). Units G = a0 = ordinary mass = 1, so only x = Re / r_M matters, r_M = sqrt(G M / a0).

**How fast it breaks** (`dhc1_orbit.py`). Cluster: cold charge 5.41/6.41 of an NFW mass, concentration 5, r200 = sqrt(3) sigma / (10 H0). Members move in it with its own spread of speeds. The rate is K x 200 km/s x density x the share of meetings at 900 km/s or more, averaged over the orbit, for members seen inside the voting zone.

| | main | kind to the theory |
|---|---|---|
| sideways speed s | 0.35 (the house's number) | 0.7 |
| r_out: the smaller of the push's edge and the tide's | 0.25 kpc for each km/s of (G M a0)^(1/4) | half of that |
| breaking rate | the median member's | the lowest sixth's |
| time since falling in | thirds at 3.2, 5.3, 7.1 billion years (quartiles of the inner zones, Pasquali and others 2019, 1901.04238) | 3.2 for all |
| not really inside | 22 per cent (the same paper's limit for the inner zones) | 30 per cent |

The forecast of a galaxy is F = log10 of the mass inside Re after over before, times the share that is really inside. Its x comes from the dynamical mass that a lone galaxy of its light, size and colour has, split by the law into stars and cold charge; so no star mass from colours is used.

**Beside it, for the random speed:** the same two halos, isotropic Jeans, light-weighted inside Re: F_s = the change of log10 of the squared random speed.

## 3. The galaxies

**Who lives in a cluster** (positions and redshifts only; SDSS DR17, `_external_data/lam1_sdss_specobj_2026_11_03`, 702,177 galaxies at 0.008 < z < 0.17). Densest places first; centre, redshift and speed spread (gapper) found by repetition inside r200; doubles merged. A **cluster** has sigma of 500 km/s or more and 30 or more members inside r200. Check: Coma, A2199, A2142, A85, A2029, A119, A1367, A1795, A2255, A2063, A2670, A1650 must come back within 0.3 degrees and 25 per cent of their published spreads (done in development: they do).

**The galaxies:** MaNGA, dynamical masses by JAM (`_external_data/lam1_dynpop_2026_11_03`, Zhu and others 2023). One entry per mangaid, quality 1 or better, 0.015 < z < 0.13, NSA star mass above 10^9.8 (h = 1 as in the file).
- **Inside (voting zone):** within 0.5 r200 of a cluster on the sky and within 1.5 sigma of its redshift, not the brightest MaNGA or NSA galaxy within 0.1 r200 of the centre. The cluster's redshift gives the distance.
- **Lone:** more than 3 r200 from every system with sigma of 300 or more and 10 or more members.
- Counted in development, before the mass cut: 473 inside, in 122 clusters; about 3,500 lone. No mass was read.

**The number.** y = log10 of the total mass inside Re (JAM, mass follows light, cylindrical). On lone galaxies alone y is fitted by log light, log Re, colour g - r (full second order), and Sersic index, axis ratio, log redshift (first order), with outliers beyond 3 spreads left out. **Delta = the mean of y less that fit over the galaxies inside** (same clipping, same width), error by drawing clusters and lone galaxies again.

**Error for the words:** Delta's own and 0.02 dex for stars that differ with place at equal colour, added in squares. The ordinary cause goes the theory's way: cluster galaxies are older, so their stars are, if anything, heavier for their light.

## 4. The word, per footing

- **RULED OUT:** Delta lies 5 or more errors below the main forecast **and** 3 or more below the kind one. That means the breaking of settled halos by a cluster's charge, as the law of meetings has it.
- **STRAINED:** 3 or more below the main forecast, but not both of the above.
- **SEEN:** 3 or more errors above zero, and not 3 below the kind forecast.
- **CANNOT TELL:** anything else.
- **NOT EVALUABLE:** a known answer fails.

**Rows** (FRAGILE if one that votes gives another word; a row votes if its error is below a third of the main forecast): (a) quality 2 or better; (b) within 0.3 r200; (c) sigma of 700 or more; (d) no colour in the fit; (e) each galaxy inside against its 20 nearest lone ones in light, size and colour, in place of the fit; (f) total mass from JAM with stars and an NFW halo; the same with a free inner slope; (g) red galaxies only; (h) the lighter and the heavier half; (i) z above 0.03 (without Coma); (j) distance from each galaxy's own redshift; (k) **the squared random speed inside Re** in place of the mass, against F_s; (l) stars with Sersic index 1.5 in the forecast.

**Beside, no vote:** Delta by distance from the centre out to 3 r200, and by the system's sigma from 200 km/s up. The forecast grows with both; ordinary halos expect about none (satellites lose their outer parts, not their middles).

## 5. Known answers, before the reading

1. A halo with nothing broken stays on the law: log mass inside Re moves by less than 0.005 at x = 0.2, 0.5 and 1. Everything broken at once at round speed (s = 1): the same.
2. Steps half as long and twice the charges: F moves by less than 0.02.
3. The share of fast meetings against drawn numbers (0.01).
4. **Planted:** lone galaxies drawn to match those inside in light, size, colour and redshift, 200 times. Nothing planted: mean Delta 0 within 0.01. The main forecast planted: it comes back within 0.01, and the word is SEEN in 95 of 100.
5. **Sabotage:** the labels inside and lone swapped for the fit must fail 4, exit 1.

## 6. A second program

Written blind from this page by someone who has not seen this lane's numbers: its own cluster list, its own falling halo, its own fit. Until it is in, every word carries "one program". If the two differ, the milder word counts.

## 7. What a word may say

- **RULED OUT:** a settled halo is not broken by charge that runs through it at more than 900 km/s, or cluster members would show it. **It does not touch** the law of galaxies, the push, or how lone halos settle; it takes away one clause. The smallest change left would be that charge at rest neither rubs nor breaks. Whether clusters still get their heavy middles then is a question for the next page, not this one.
- **SEEN:** a forecast written on 24 December, before it was looked at, comes true where ordinary halos expect nothing. That would be the form's first point over them.
- **STRAINED, CANNOT TELL:** as they read.
- Nothing here is evidence for or against ordinary halos beyond "they expect about no difference".

**Expected now:** RULED OUT 0.75, STRAINED 0.1, CANNOT TELL 0.1, SEEN 0.05.

Termination line: DHC1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
