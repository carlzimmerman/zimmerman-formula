# SSC1: how fast do star clusters sink in NGC 5846-UDG1, and what does that say about the extra pull?

**Result, 22 December 2026. The law on ordinary matter alone fits, and so does a cold halo that can move; the two cannot be told apart here. A stiff extra field, one that does
not react to the clusters, is clearly worse than both. That last statement hangs on the two brightest clusters.**

![The 33 clusters and what each world expects](ssc1_figure.png)

Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt are never pooled.

## Why this test

A heavy cluster drags a wake behind it and sinks. Three explanations of the extra pull give the same rotation curve and still sink clusters at different speeds:

- **L**, the law on stars alone: only stars make a wake, but the law strengthens it. Fast sinking, then a stop near 0.5 to 0.8 kpc.
- **H**, a cold halo with the same total pull that can move: it makes a wake too. Slower sinking, all the way to the middle.
- **S**, the same total pull from something stiff: nearly no sinking in ten billion years.

A search of the literature found no earlier test of this galaxy that compares a law of this kind with a halo of equal rotation. That is a search, not a proof.

## Words by the rules frozen beforehand

Mean distance of the 33 clusters in four brightness bins, brightest first (2, 7, 12 and 12 clusters): 0.20, 1.29, 1.88 and 1.98 kpc.

| | canonical | alt |
|---|---|---|
| L, law on stars alone | HOLDS (p 0.47) | HOLDS (p 0.60) |
| H, cold halo that can move | HOLDS (p 0.91) | HOLDS (p 0.82) |
| S, stiff field | FAILS (p 0.002) | FAILS (p 0.001) |
| L against H | CANNOT TELL (-0.9) | CANNOT TELL (-0.3) |
| L against S | L PREFERRED (+18.2) | L PREFERRED (+22.8) |
| H against S | H PREFERRED (+19.1) | H PREFERRED (+23.1) |
| eight variations | steady | FRAGILE: S becomes STRAINED in two of eight |

p values move by about 0.01 with the random draw. No world is marked WOULD HAVE A NUCLEUS. With bright and faint bins swapped all three worlds fail, so the test can fail.
Ordinary halos of 1e9 to 1e10.5 Msun fit as well (canonical, p 0.29 to 1.00).

**Odds written beforehand:** L preferred over S (0.35): happened. L FAILS (0.20): did not. L and H CANNOT TELL (0.55): happened. At least one word FRAGILE (0.75): happened.

## Weak points, in order of weight

1. **Two clusters carry it.** Both sit about 0.2 kpc from the middle. Without them S fits too (p 0.47 and 0.29) and the three worlds are level. Graded cluster by cluster instead of in bins, S
   is allowed (p 0.39 and 0.22), and L leads it by 4.7 and 9.5 instead of 18 and 23.
2. **Where clusters were born.** The test assumes heavy and light clusters started with the same spread. If the heaviest were born within about a third of the stars' own size, S fits
   (p 0.23 and 0.17 at 0.35 times). At half the size it is STRAINED.
3. **Edge of the start sizes.** The best start of S sits at the edge of the frozen range. With starts of 0.85 allowed, S on the canonical footing would read STRAINED (p 0.010), not FAILS;
   on alt it stays FAILS (p 0.0015). L and H stay preferred.
4. **The fast model is rough.** Three of the later simulations miss the frozen 25 per cent line (DEPARTURES D13). In the direct simulation of the whole system the heaviest nine clusters end at
   0.78 kpc in L, where the fast model says 0.59; 2.61 against 2.36 in H; 3.17 against 3.21 in S. Stretching all distances of L and H by up to 1.35 leaves both at HOLDS.
5. **Cluster speeds are not explained by any of the three.** Measured 29.8 +6.4 -4.9 km/s; the best cases give 17 to 21. That is about two errors, not graded here, and it counts against L, H and S alike.
6. One galaxy, one distance, one mass-to-light ratio; no mergers of clusters, no mass loss except as a variation; the galaxy is taken as lonely.

## What it means

- For the law: it had to sink clusters fast without piling them up in a nucleus, with nothing fitted to this galaxy except the start size, and it did. A pass, not a confirmation.
- For form B: its static equation survives a test it could have failed. The test does not say whether the extra pull is the law acting on stars or a halo that moves.
- For any picture with an extra pull that does not react to what moves through it: this galaxy speaks against it unless its heaviest clusters were born near the middle.
- How much sinking is needed: S would need its friction about three times stronger to be allowed and about eight times to fit as well as L and H.

**What could tell L from H.** In L clusters stop short of the middle; in H the heaviest arrive there and build a nucleus. Many faint galaxies with cluster distances, not this one alone, would show it.

## Data

- First set: figure 2 of Bar, Danieli and Blum 2022 (arXiv:2202.10179). The figure is a vector drawing; the 33 points were read from it and return the paper's own four means within 0.01 kpc.
- Second set, information: 20 clusters confirmed by speed (Haacke et al. 2025, arXiv:2504.03132, table 2). Same words (S p 0.0015 and 0.0003), but mostly the same clusters, so it is not a second
  test. It shows that both brightest clusters belong to the galaxy (2137.8 and 2143.5 km/s, each at 0.10 effective radii).

## Order of events

Criteria fa3455d6cb (12:40), programs f7d03711f3 (13:13), calibration and power 50ced52edf (13:38), data ebaec86991 (13:40), then the words. Known beforehand: that bright clusters sit
closer in. Everything marked post hoc carries no word.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`; `ssc1_model.py`, `ssc1_wake.py` (simulation), `ssc1_fast.py`, `ssc1_step.c`, `ssc1_calibrate.py`, `ssc1_pool.py`, `ssc1_compare.py` (words); `ssc1_full.py` (whole system,
directly); `ssc1_data.py`, `ssc1_second_data.py`; `ssc1_posthoc.py`, `ssc1_bornin.py`, `ssc1_edges.py`; outputs `*.out`; `runs/` simulation logs. The pools are not kept in the repository: set
`SSC1_CACHE` to a folder, run `ssc1_pool.py` for each world, footing and variation, then `ssc1_compare.py ssc1_data.json`.
