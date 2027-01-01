# MPD6 result: a Gaia DR4 sample made for the first 400 pc tightens our own Jeans measurement threefold, and the word is CANNOT TELL on both footings (n = 2.09 canonical, 2.50 alt); the north-south difference of the disc is now the only large error

2027-01-01. [Frozen page](FROZEN_CRITERIA.md) 6f70399c8e (sha256 c17b16ea39eb12ab7933f31b08c0d90e8878aa0952648c4587d7f4a0d5ebc74d),
committed alone before any program, before any row of the sample was fetched, and before any position or velocity was
read. [Departures](DEPARTURES.md): D1 (transport only), D2 (a quoted range), D3 (POST_HOC, information). **INFORMATION
ONLY.** DR4 is public and the measurer is the theory's author: not blind under G16-P, moves no gate word.
kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle.

## The words

| | canonical | alt |
|---|---|---|
| **Scored: Seg = Phi(0.4) - Phi(0.1) = 242.5 +- 8.5 (stat) +- 47.4 (total)** against ODF1's smallest segment over MPD2's 25 counts | 341.6: n = **+2.09, CANNOT TELL** | 361.1: n = **+2.50, CANNOT TELL** |
| Second line: Full = Phi(0.4) - Phi(0) = 262.0 +- 9.7 (stat) +- 54.2 (total) against ODF1's smallest Phi(0.4) | 376.1: n = +2.11, CANNOT TELL | 397.7: n = +2.51, CANNOT TELL |
| Mocks (four families, five seeds each, this geometry) | PASS: Seg mean bias +0.3, 0.0, -3.8, -2.3 %; Full -1.1, -2.4, -6.9, -3.5 % | |
| Sabotages S1, S2, S3 | all bite on every family (Seg +77 to +79 %, +29 to +37 %, +37 to +44 %) | |
| S4 (no dereddening, information) | bites hard: -68 % | |
| K2 rows | PASS: 24 range files, 554,390 rows = the archive's COUNT, no duplicates, hashes logged | |

**In plain words.** The new sample has 129,538 red giants within 800 pc of the Sun at every latitude, about 8,500 in
each 25-pc slice near the plane (MPD3 had 330 in its lowest 50-pc slice). The measured segment, 242.5, is almost
MPD3's 236.7, and the statistical error fell from 13.7 to 8.5 and the total from 76.4 to 47.4. ODF1's flattened shape
needs at least 341.6 (canonical) or 361.1 (alt). That is 12 and 14 statistical sigma above the measurement, and 2.1
and 2.5 total sigma, just above the 2-sigma line and below the 3-sigma line, so the frozen word is CANNOT TELL on
both footings. Every one of the 20 systematic variants lies between 205.5 and 270.8, all below 341.6.

The one error that keeps the word from EXCLUDES is the north-south difference: the north half gives 270.8 and the
south half 205.5, the same gap of 65 to 70 that MPD3 found at |b| >= 20 deg. With a sample that now reaches the plane
on both sides, this is not a sampling artefact; it reads as a real north-south asymmetry of the disc (the vertical
wave seen by Gaia), which a one-dimensional equilibrium Jeans analysis cannot remove. Without that term the error
would be 29.7 and n would be 3.3 / 4.0 (D3, POST_HOC, cannot turn the word). The measurement sits with stars and gas
alone (189.6 to 280.8 over the 25 counts, n from -1.1 to +0.8) and with Widmark+2021's 301.8 (Full -0.7 sigma).

## 1. The sample (COMPUTED, `mpd6_fetch.py`, `mpd6_fetch.log`)

- ESA Gaia archive, anonymous TAP only (no login). 24 source_id ranges, joined with `all_source_rvs` for the
  RV-variability veto; three ranges (07, 14, 20) had to be fetched in sub-ranges (D1). 554,390 rows, equal to the
  archive's COUNT; each range's sha256 is in the log. Rows stored outside git in `_external_data/mpd6_dr4/`.
- Tracer: dereddened M0 = G + 5 log10(w) - 10 - ag in [-1, 1], bp_rp - ebpminrp >= 0.9, ag <= 2.5, d <= 0.8 kpc,
  ruwe < 1.4, parallax_over_error >= 10. 130,121 stars before the extinction cap, 583 (0.45 %) dropped by it, 6 rows
  without extinction. 129,538 tracers; 126,992 with single-star RVs. All 31 slices below 0.775 kpc are valid; the
  lowest is at 12.5 pc.
- <v_z^2>^0.5 rises from 17.7 km/s in the plane to 18.2 at 0.1 kpc and 23.2 at 0.4 kpc.

## 2. Systematics (COMPUTED, `mpd6.py`, `mpd6.out`)

| systematic | Seg values | shift | Full values | shift |
|---|---|---|---|---|
| (a) parallax bias x0 / x2 | 250.4 / 229.5 | 13.1 | 271.6 / 246.0 | 16.0 |
| (b) abs(b) >= 5 deg | 239.6 | 2.9 | 258.0 | 3.9 |
| (c) M0 [-1, 0] / [0, 1] | 225.5 / 243.3 | 17.1 | 242.9 / 263.3 | 19.0 |
| (d) z_sun 0 / 27 pc | 243.4 / 236.5 | 6.0 | 262.0 / 256.9 | 5.0 |
| (e) sextic s2 / lower ln nu | 251.2 / 236.2 | 8.7 | 268.1 / 277.7 | 15.7 |
| (f) s2 fitted to 0.5 / 0.7 kpc | 245.5 / 243.4 | 3.0 | 263.8 / 262.8 | 1.8 |
| (g) tilt off | 238.1 | 4.4 | 257.2 | 4.7 |
| (h) north / south | 270.8 / 205.5 | **37.0** | 291.4 / 223.7 | **38.2** |
| (i) half-width 0.3 kpc | 244.8 | 2.2 | 264.6 | 2.7 |
| (j) extinction x0.8 / x1.2 | 238.0 / 243.9 | 4.5 | 257.6 / 262.7 | 4.3 |
| (k) cap ag <= 1.5 | 235.6 | 6.9 | 254.3 | 7.7 |
| (l) d <= 0.6 kpc | 236.2 | 6.3 | 255.9 | 6.1 |
| (m) 50-pc slices | 243.7 | 1.1 | 261.6 | 0.4 |
| bootstrap (200) | | 8.5 | | 9.7 |
| mock floor (3.75 % / 6.88 %) | | 9.1 | | 18.0 |
| **total** | | **47.4** | | **54.2** |

Compared with MPD3: the Sun's height (29 there, 6 here), the latitude cut (24 there, 3 here) and the fit choices (25
there, 9 here) shrink with a sample that reaches the plane. The extinction treatment moves the result little when
scaled by 20 % (4.5), though the dust mock shows that leaving dust out entirely would ruin the estimate (S4).
The north-south term does not shrink.

## 3. Model side (`mpd3_models.json`, MPD2's program, f = 1)

ODF1's smallest segment over the 25 counts: 341.6 canonical, 361.1 alt (the "high" row on McKee's count, whole
galaxy); smallest Phi(0.4): 376.1, 397.7. Baryons alone: segment 189.6 to 280.8, Phi(0.4) 209.3 to 308.0 (D2: MPD3's
RESULT quoted 211.2 for the segment's lower end; the file's range is used).

## 4. What this says for the decision between keeping the flattened shape under G16-P and dropping it

- Our own two Jeans measurements (MPD3, MPD6) agree with each other (236.7, 242.5) and with stars and gas alone,
  and lie below ODF1's smallest value in every variant tried. By the frozen rules neither reaches 3 sigma: MPD3
  ALLOWS (too loose), MPD6 CANNOT TELL.
- What holds the word back is not the sample any more but the disc's north-south asymmetry. A sharper test would need
  a method that models the asymmetry (the phase-spiral approach of Widmark+2021, whose 301.8 +- 6.0 EXCLUDES the shape
  in MPD2) or a frozen rule that treats the two hemispheres as one measurement of a disturbed disc. Writing such a rule
  now, after seeing this run, would be post hoc; it would have to be frozen and tested on a fresh sample.

## 5. Tags and limits

- COMPUTED: `mpd6.py`, `mpd6_fetch.py` (sha256 in `SHA256SUMS`). Quoted: Widmark+2021, MPD3's numbers. FITTED: kappa,
  5.41, L*. No theorem claimed; no Lean file.
- Mocks are equilibrium, one-dimensional, isothermal, north-south symmetric and error-free (apart from the dust
  family's extinction noise); the floor covers their biases only. They cannot test the north-south asymmetry.
- One program; no second program was registered (the word is CANNOT TELL, and the largest term is in the data, not
  the code). One data run (161 s, mocks included). Nothing deposited; nothing graded.

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), [`DEPARTURES.md`](DEPARTURES.md), [`mpd6.py`](mpd6.py), [`mpd6.out`](mpd6.out),
[`mpd6_results.json`](mpd6_results.json), [`mpd6_fetch.py`](mpd6_fetch.py), [`mpd6_fetch.log`](mpd6_fetch.log),
`mpd6_mocks_SABOTAGE_{none,S1,S2,S3,S4}.out`, `SHA256SUMS`.
