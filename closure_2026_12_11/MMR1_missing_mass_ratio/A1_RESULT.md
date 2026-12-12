# MMR1 A1 RESULT: three KiDS isolated-lens rows of the law alone, reconciled by per-bin shape

2026-12-11. Criteria `A1_FROZEN_CRITERIA.md` (local 5f14cbff66, origin 0ae99d29dd; committed alone). Script `mmr1a1.py`
-> `mmr1a1.out`, `mmr1a1.json`, `mmr1a1_shapes_canonical.png`, `mmr1a1_shapes_alt.png`; run log `run_a1.txt`.
Departures A1-D1 and A1-D2 in `DEPARTURES.md`. Carl's decision (2026-12-11). Information only: adopts nothing,
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Not blind (criteria section 0).

## The word: **RECONCILED** (canonical and alt). MMR1's conclusion **HOLDS** by the frozen rule, with a sharper statement

All three rows are **the law alone on the baryons**. None adds rule 6, an external field or a 2-halo term. They differ
in data product, in the baryon mass, and above all in the **question** asked:

| row | data | baryons | question | law alone reads |
|---|---|---|---|---|
| card G11c (V3W W3 D1) = H3 | Brouwer 2021 Fig 3 ESD, 4 bins | F2 stack: stars, cold gas, hot gas fhot 0.5 | one free amplitude, R <= 0.31 Mpc, \|A - 1\| <= 2 sigma with a 0.20 systematic | A 1.129 +- 0.206 / 1.035 +- 0.187: PASSES |
| CCC1 / DCS1 KiDS RAR = H1 | Brouwer 2021 Fig 9 RAR, 4 bins, 60 points | Brouwer's own g_bar | absolute chi2, all radii, no amplitude or M* nuisance | 268.58 / 207.79 vs 94.98: FAILS |
| CCC1 G11a W1 law alone = H2 = MMR1's R | B21 stack through G11R1, 48 points | M_b (record bins) for lens, neighbours and host | absolute chi2 (KRR1 grade); MMR1 took per-window GLS amplitudes | 113.74 / 126.79 vs 73.68: FAILS; amplitudes ~1 |

When **the same question** is asked of every harness, every harness gives **the same answer** on both footings:

| harness | Q-card (inner amplitude, card rule) | Q-abs (chi2 at A = 1) | free amplitude N1 | per-bin amplitudes N3 | M* +-0.17 dex N2 |
|---|---|---|---|---|---|
| H1 Fig 9 RAR | 1.294 +- 0.210 / 1.183 +- 0.208 **PASS** | 268.6 / 207.8 (line 95.0) **FAIL** | A 1.40 / 1.28, chi2 127.3 / 126.0 | 121.4 / 120.0 | 157.2 / 131.8 (at the +0.17 edge) |
| H2 B21 stack (G11R1) | 1.098 +- 0.206 / 1.003 +- 0.205 **PASS** | 113.7 / 126.8 (line 73.7) **FAIL** | A 1.00 / 0.92, chi2 113.7 / 114.2 | 109.4 / 109.9 | not run (as frozen) |
| H3 Fig 3 ESD (card) | 1.129 +- 0.206 / 1.035 +- 0.187 **PASS** | 160.7 / 127.6 all radii (line 95.0) **FAIL**; primary set 71.9 / 58.9 (line 58.7) **FAIL** | A 1.18 / 1.08, chi2 120.0 / 118.3 | 117.9 / 116.1 | not run (as frozen) |
| H4 Nobins (beside) | 1.302 / 1.191 PASS | 193.7 / 132.6 (line 34.7) FAIL | A 1.40 / 1.28, chi2 51.1 / 49.7 | = N1 | 81.6 / 55.8 (edge) |

So there is no disagreement between record rows. **The card's pass is an amplitude pass inside 0.31 Mpc. The card's own
data at the card's own model fail the absolute chi2 too** (71.9 / 58.9 on its 32 primary points against 58.7). Every
harness passes the amplitude question and fails the absolute one.

**Where the fails sit.** No free amplitude, no per-bin amplitude and no M* shift inside +-0.17 dex brings any harness
under its line, so every fail is **shape**:
- **H2 (the G11a row and MMR1's R):** in the **outer zone** (G1M, G3M at 0.76 and 1.9 Mpc). The inner zone passes
  (47.1 / 39.9 on 24 points, line 47.8); the outer zone fails (66.7 / 86.9). There the data fall **below** the law in
  the massive bins (bin 4 outer A 0.86 / 0.78; MMR1's G3M bins 2-4 R 0.67-0.83). The model's neighbours and host
  carry the law out to those radii.
- **H1 and H3 (Brouwer's isolated profiles, no neighbours in the model):** fail **in both zones**. The data rise
  **above** the law outward: H1 outer cells 1.34-1.69, H3 outer cells 0.95-1.33.
- So the outer residual changes sign with what the model puts at large radius. The law on the lens alone runs low
  there; the law with neighbours and host runs high.

**Per-bin shape: shortfall cells.** A shortfall cell is one with (A - 1)/hypot(sigma, 0.20 A) >= +3. There is **none**
on either footing in any harness, so MMR1's conclusion **HOLDS** as frozen. The sharper statement:

> The law alone is not short at KiDS isolated-lens radii in any mass bin x zone cell beyond a 0.20 baryon-mass
> systematic. Its KiDS fails are shape fails: outside 0.31 Mpc in the stack with neighbours (law above data), and in
> both zones in Brouwer's isolated profiles (data rising above the law outward). MMR1's single-window R ~ 1 hid a
> chi2 of 113.7 / 126.8 on 48 points that sits in the outer windows.

Beside (decides nothing): without the 0.20 systematic, H1 cells read >= +3 sigma short in bins 2-4, inner and outer
(canonical; alt: bins 2-3 outer and bin 4 in both zones), and H3 in bins 3-4 outer (canonical only). H1's overall amplitude is
1.40 / 1.28, and its best M* shift sits at the +0.17 dex edge. KGD1 L1's best a0 on the Nobins file is 1.89e-10, 2.0 / 1.7 times
the footing values, which is the same offset read as a0. With Brouwer's own g_bar (stars and cold gas), **the law
alone is 1.3-1.4x short at KiDS radii, about the size of the baryon-mass systematic**. With the record's larger baryon
inventories (F2's hot gas, the B21 bins' masses) it is 1.0-1.2x. Whether KiDS shows a shortfall of the law alone is
therefore a baryon-inventory question at the 0.15-0.2 dex level, not a mass-trend one. This does not move the massive
centres (SLACS 1.8, X-COP 1.6, cluster inner 2.5), which stand well clear of it.

## Checks

| check | result |
|---|---|
| K0 H1 | 268.5756494 / 207.7853812, rel 0 PASS |
| K0 H2 | KRR1 grade 113.736 / 126.795 = this lane's block chi2 over the grade's 48 indices (rel 0) PASS |
| K0 H3 | law profile = X53 (L) to 0; primary A 1.128998 / 1.034652 = V3W PASS |
| K0 H4 | frozen reference FAILS (193.7 / 132.6 vs 49.63 / 48.28): the reference was misread (A1-D1); corrected K0b, KGD1's chi2_min 46.73 at log a0 -9.7235, PASS (46.731). H4 is beside only and decides nothing |
| MUTATE M0 null | Q-abs passes in 0.985-0.995 of 200 draws (line 0.95) |
| MUTATE M1 outer x 1.5 | localised "outer" in 0.995-1.0 (line 0.90) |
| MUTATE M2 amplitude x 1.3 | N1 absorbs it in 0.985-0.995 (line 0.90) |
| MUTATE M3 residual shuffle (beside) | H1 "both" in 1.0 of shuffles: its fail is spread across points, not tied to their order. H2 shuffled reads "outer" in only 0.21 / 0.11, so its outer-zone localisation is real, not a count effect |
| MUTATE | **BITES** (both harnesses, both footings) |
| Peak RSS / time | 1.59 GB / 36 s |

## Limits

- The law alone throughout.
- Brouwer's g_bar is taken as given.
- H1 radii for the zone split use the bin-median mass (point-mass inversion).
- H2's outer windows include neighbours and host as the harness models them.
- No 2-halo or external-field term is tested here, so the outer sign change is reported, not explained.
- No Lean (no new algebra).
