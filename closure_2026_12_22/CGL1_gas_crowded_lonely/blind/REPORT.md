# Blind repeat of CGL1: summary of the agent's report (2026-12-22)

Own code, written from scratch; forbidden to open the lane, its data or its log messages. It saw one CGL1 commit line without numbers, and one older line on X-ray gas (HGR1); it used neither.
56,485 red galaxies; 8 empty places per galaxy in two sets; 40 patches; rings in 1e-8, dust-cleaned map, both sets.

| | 0-250 | 250-500 | 500-1000 | 1000-2000 |
|---|---|---|---|---|
| crowded | 15.86 +- 5.64 | 12.86 +- 4.52 | 7.48 +- 3.50 | 0.50 +- 2.24 |
| lonely | -8.26 +- 3.43 | -8.16 +- 2.83 | -8.25 +- 2.27 | -4.50 +- 1.87 |
| crowded, standard map | 20.89 +- 3.96 | 24.07 +- 3.09 | 16.99 +- 2.44 | 4.76 +- 1.50 |
| lonely, standard map | -9.99 +- 2.59 | -4.78 +- 2.30 | -2.89 +- 1.83 | -1.22 +- 1.35 |

Gas that fits (U, star masses; no small-sample correction), dust-cleaned:

| edge, kpc | crowded, canonical | crowded, alt | lonely, canonical | lonely, alt |
|---|---|---|---|---|
| 250 | 7.73 [-2.32, 13.60] | 7.26 [-2.16, 12.82] | 2.36 [-4.90, 7.42] | 2.21 [-4.58, 6.98] |
| 400 | 4.35 [0.20, 7.07] | 4.09 [0.18, 6.65] | 1.16 [-2.29, 3.54] | 1.08 [-2.15, 3.32] |
| 700 | 2.60 [1.11, 3.78] | 2.44 [1.04, 3.54] | 0.45 [-1.18, 1.62] | 0.42 [-1.10, 1.52] |
| 1000 | 2.10 [1.18, 2.84] | 1.97 [1.11, 2.66] | 0.00 [-1.05, 1.00] | 0.00 [-0.98, 0.93] |

Its two sets of empty places for the crowded quarter, canonical, 700 kpc: 2.04 [-0.29, 3.41] and 3.14 [1.90, 4.18].
Its verdict: crowded, around the need for edges of 250 and 400 kpc, below it for 700 and 1000; lonely, not decided for small edges because the zero level is off by as much as the signal.
Design flaws it named: the galaxy list is itself cut for isolation; no term for the neighbours' gas; the edge decides the answer; dust cleaning, radio light and clusters in the empty places can hide pressure; dust leaking into the standard map and projected neighbours can fake it.
Checks passed: ring code against a slow version, planted sources, empty places as galaxies (p 0.57 and 0.27), virial balance.
