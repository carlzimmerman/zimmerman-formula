# SMD1 addendum: one disc was not new, the nearest distances are too long, and where sharper gas maps exist

26 December 2026, after the result. Found while looking for sharper maps of the slowest gas-rich discs. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L\* are FITTED. Footings canonical / alt, never pooled.

## 1. A fault of this lane: one of the 95 discs had been read before
WALLABY J130314-172514 is UGCA 320, which is DDO 161. SPARC holds it, and so does the ring store of RGO1. The lane looked for repeats by name only, and a WALLABY name does not show this. All 56 WALLABY discs on the list have now been checked by their other names (NED): it is the only repeat. It is too heavy for Q1, so **Q1 does not change**. Q2 again without it, each program as frozen (`smd1_repeat.py`, `.out`):

| Q2, all masses | as published, 95 | without the repeat, 94 |
|---|---|---|
| first program | -0.072 / -0.073 +- 0.024 | **-0.062 / -0.063 +- 0.025: LAG SHOWS**, FRAGILE (5 of 13 ways) |
| second program | -0.087 / -0.089 +- 0.025 | **-0.078 / -0.079 +- 0.026: LAG SHOWS**, FRAGILE (2 of 13; alt 1) |

**The word stands and is weaker:** 2.5 and 2.8 errors from the law by the programs' own errors, about 2 by resampling. Quote these numbers, and 94 discs.

## 2. A fault, open when this was written: WALLABY's distances
**Mended since, the same day: [SMD2](../SMD2_wallaby_distances_mended/RESULT.md). The lag outlives it (-0.064 / -0.065 +- 0.026, 93 discs), and the older lanes' slopes move by less than 0.003. The two discs named below are not typical: a distance from red giants can be had only for discs that are truly near.**

The table takes the catalogue's distances: speed seen from the Sun over 70, with nothing taken off for the motion of the Local Group. Towards these fields that makes near discs look too far. The law's speed goes with the square root of the distance, exactly, so a disc set too far looks too slow.

- **Two of the slowest gas-rich discs have a distance from their own old stars (TRGB), and both are some 40 per cent nearer than the table says.** UGCA 320: 6.03 Mpc (Karachentsev et al. 2017), not 10.6; its miss halves, -0.247 to -0.124. KK 176: 7.11 Mpc (Cosmicflows-4), not 11.8; -0.225 to -0.115. Both would still lie below the law.
- The only other WALLABY disc here with a distance that does not lean on its spin is NGC 5054 (a supernova): 25.4 Mpc, where the table has 24.9. That one is right, and gas-poor.
- The frame of the Local Group alone would lift the misses by 0.05 to 0.08 in most of the nearest discs (inside 16 Mpc), by 0.03 near 20 Mpc, and by 0.02 in the middle of all of them (`smd1_frame.py`, `.out`). It is not a full cure: both stars' distances are shorter still.
- **What this does to the slope is not computed here.** It needs its own rules first. Until then the WALLABY part of Q1 and Q2 carries this doubt. Other lanes that took WALLABY's distances from the same column carry it too.

## 3. Sharper gas maps of the twelve slowest gas-rich discs
Twelve slowest with more than three times as much gas as stars. "Sharper" means against the map the speed came from. Archives were asked for their lists only; no map was fetched.

| disc | miss, canonical | sharper map in public? |
|---|---|---|
| DDO 50 (Holmberg II) | -0.315 | the speed already comes from sharp maps. Its tilt is in dispute: 50 degrees (Oh et al. 2015, used here) or 33 +- 5 (Iorio et al. 2017) |
| UGCA 320 | -0.247 | **yes, the best of all:** MeerKAT (MHONGOOSE), about 7 arcsec, cube public; and WALLABY at 12. Known already: lane U320 graded the law on it. MeerKAT's newer study finds a fifth of the gas out of step and signs of a tug by UGCA 319 |
| DDO 164 | -0.235 | **yes:** WALLABY at 12 arcsec, with a rotation model |
| AHC J223902.0+383211 | -0.232 | none found |
| KK 176 | -0.225 | **yes:** WALLABY at 12 arcsec, no model made |
| UGC 4543 | -0.218 | none found to fetch; the Westerbork survey's page shows no cube |
| UGCA 312 | -0.213 | no: ASKAP at 30 arcsec only; ATCA raw data are coarser |
| UGC 4173 | -0.207 | as UGC 4543 |
| UGC 7916 | -0.171 | as UGC 4543 |
| AHC J133042.2+294735 | -0.171 | none found |
| ESO 435-G039 | -0.156 | no; but the full WALLABY survey has looked at this field again (30 arcsec, public since 7 December 2026): a second, independent look |
| AHC J130830.2+543756 | -0.146 | none found |

**What the sharper WALLABY models say already** (public catalogue, same team, same telescope, so not independent):

| disc | 30 arcsec, used here | 12 arcsec, at the same place |
|---|---|---|
| UGCA 320 | 58 km/s, tilt 78 | 59 km/s, tilt 79 |
| DDO 164 | 46 km/s, tilt 50 | 52 +- 3 km/s, tilt 50 |

A blurred beam does not explain UGCA 320, and explains at most a fifth to a quarter of DDO 164's miss (+0.05 of 0.235).

**Not looked at:** the raw archives of the VLA and of MeerKAT, which gave no list to a plain query. There may be unreduced data there.

## 4. What it means
Sharper maps exist for 3 of the 12, too few to settle the question. The distances come first: they can be mended for all WALLABY discs at once, and they are already seen to matter in the two that can be checked.

Sources: MHONGOOSE UGCA 320 (arXiv 2603.25386) and its data page; WALLABY pilot phase 2 (arXiv 2409.13130), table `Wallaby_dr2_high_res_catalogue`; Karachentsev et al. 2017 (arXiv 1704.07648); Cosmicflows-4 (Tully et al. 2023); Iorio et al. 2017 (arXiv 1611.03865); archives CASDA, ATOA, ASTRON, NED.
