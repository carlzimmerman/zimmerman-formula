# HBM2 result: Zhou's Arecibo galaxies from their raw lines

2026-12-25. Rules `FROZEN_CRITERIA.md` (committed alone, before the download), `DEPARTURES.md` D1 to D3. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle. One program, not blind; the blind second one is still owed.

## Word: LOW on both footings, not fragile by the frozen rows

log10 of the pull read over the law's pull, 95 per cent, outside errors included.

| | canonical | alt |
|---|---|---|
| A, the record's 99 raw lines | -0.27 [-0.43, -0.11] | -0.31 [-0.46, -0.15] |
| C, 44 of Zhou's 45, raw lines | -0.48 [-0.67, -0.26] | -0.52 [-0.72, -0.26] |
| apart, in joint errors (limit 2) | 1.7 | 1.5 |
| A + C | -0.43 [-0.56, -0.24] | -0.48 [-0.62, -0.31] |

All six counted rows read LOW on both footings (`hbm2_sum.out`). HBM1's split (TWO ANSWERS) came in part from published widths: the same 44 read -0.59 from widths. Line against width, galaxy by galaxy: +0.11 +- 0.03.

## Do not quote the joint -0.43 alone (after the fact)

**Six galaxies above signal to noise 40, all in C, pull it down.** The model gives one turbulence and one curve rise to all galaxies. Six very bright lines fix both for all 143, at values A does not share (rise 0.36 against 0.70). Without the six:

| | canonical | alt |
|---|---|---|
| C, 38 | -0.29 [-0.55, -0.05] | -0.32 [-0.58, -0.05] |
| apart from A | 0.1 | 0.1 |
| A + C, 137 | **-0.30 [-0.44, -0.14]** | **-0.33 [-0.48, -0.16]** |

This is the best present reading, and it is after the fact: the cut at 40 was chosen after seeing the list. **The galaxies feel about half the pull the law gives them.** It replaces HBM1's after-the-fact -0.37 / -0.40. C on its own then no longer clears -0.10; A and A + C do.

## Checks on the program
- New seeds and a finer interpolation: joint -0.43 to -0.44 canonical, -0.47 alt.
- **A fault found:** the 9 x 9 line tables were wrong by 3 to 5 in log likelihood for four very bright galaxies in C (A: at most 0.34). On 17 x 27 true nodes: A -0.27, C -0.46, joint -0.44; alt -0.31, -0.48, -0.46. The words do not move, and HBM1's A stands.

## Beside, no word (canonical)
| | |
|---|---|
| FAST's 67, published widths | -0.49 [-0.66, -0.27] |
| FAST's 67, widths raised by C's shift (0.118) | -0.28 [-0.44, -0.08] |
| ordinary halos, R1 + NFW, A + C | -0.41 [-0.54, -0.23] |
| ordinary halos, R2 + DC14, A + C | -0.29 [-0.44, -0.09] |

Ordinary halos miss as well. The class does not choose between them and the law. The halo and FAST rows with A + C carry the pull of the six bright galaxies; they were not run again without them.

## Controls
1. 372 fake lines on C's own noise: +0.001 +- 0.006 (line 0.05). PASS
2. Flux against the published one: 1.025 (0.85 to 1.15). PASS
3. HBM1's A again: -0.274 against -0.265 (0.03). PASS

## Limits
- One turbulence and one rise for all is too stiff. A model with a spread in both is the proper repair and was not made here; without the six the rise runs to its prior's edge (0.8).
- AGC 731641 has no spectrum on NED. AGC 208457's flux is 1.55 times the published one; kept, by the rule.
- No planted skies were run for A + C; HBM1's stand for the method.

## Files
`hbm2_fetch.py` -> `hbm2_manifest.json` (addresses, hashes), `hbm2.py`, `hbm2_all.sh`, `hbm2_sum.py`; after the fact `hbm2_mix.py`, `hbm2_dense.py`, `hbm2_bright.py`, each with its `.out`. Spectra and chains: `_external_data/hbm2/` (git-ignored).

## Addendum, 2026-12-25: HBM3
The stiff point named under Limits was repaired in `../HBM3_turbulence_and_rise_vary/RESULT.md`, where turbulence and rise differ from galaxy to galaxy. Quote that page's joint number, not this page's, with or without the six.
