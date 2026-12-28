# Published curves for the 55 small discs in Virgo (28 December 2026)

**Found for 34 of the 55. The best set is complete and on disk: Rubin, Waterman and Kenney (1999), 29 of our discs, every measured point. The curves that can be had today make a much weaker test than the [line widths](../README.md) did (first I wrote: about as sharp). MeerKAT's map of all Virgo (ViCTORIA) could decide; it has been observed and is not public yet.**

**Read the same day: [CANNOT TELL](RUBIN.md). With the noise measured, the chances in the table below came out too high; the corrected ones stand beside them.**

**No rotation speed of a disc in Virgo was read for this page.** Only names, tilts and how far out each curve goes. So lines for a test can still be fixed honestly. A search, not a test: nothing is graded. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## What there is ([match.out](match.out))

| source | kind | of the 55 | can it be had? |
|---|---|---|---|
| **Rubin, Waterman, Kenney 1999** ([arXiv](https://arxiv.org/abs/astro-ph/9904050)) | glowing gas along a slit, 89 galaxies | **29** | **Yes.** The plots in the arXiv source are vector drawings, so each point can be read off exactly. The paper's own tables are said to be at the journal; not found at VizieR |
| **VIVA**, Chung and others 2009 ([arXiv](https://arxiv.org/abs/0909.0781)) | hydrogen maps, 53 galaxies | **18** | **Not at the moment.** The survey's front page answers, its map pages give "not found". Maps, not curves: the curves would have to be made |
| **Chemin and others 2006** ([arXiv](https://arxiv.org/abs/astro-ph/0511417)) | glowing gas over the whole disc, 30 galaxies | 7 | Plotted only. Adds no disc the two above lack |
| **SHIVir**, inside PROBES ([arXiv](https://arxiv.org/abs/2209.09912)) | slit curves of 44 Virgo spirals | not matched | Public on [Zenodo](https://zenodo.org/records/10456320); not downloaded |
| **AVID** ([one paper](https://arxiv.org/abs/2602.21676)) | sharp hydrogen maps of 14 disturbed and 21 ordinary Virgo dwarfs | list not public | Two single galaxies published, neither among ours. Raw data are project 21A-231; whether they are open was not checked |
| **ViCTORIA**, MeerKAT ([survey paper](https://arxiv.org/abs/2411.18204)) | hydrogen over all of Virgo, out to about r200 | should cover nearly all | **Observing finished in 2024. No date or place for the hydrogen maps is given.** Its team expects about 370 resolved galaxies |

**The weak spot: the smallest discs.** The action takes most from discs below 1e9 Msun. Of our 24 such discs only 6 have anything: IC 797, IC 3033, UGC 7249, VCC 1725 and NGC 4502 (Rubin), IC 3355 (VIVA). Their Rubin curves end at 1 to 3 kpc.

Outside our 55, Rubin has a few more small Virgo discs that could be added, NGC 4498 the best of them (curve to 5 kpc) ([extra.out](extra.out)).

## How sharp would a test be? ([sharp_06.out](sharp_06.out), [sharp_09.out](sharp_09.out))

Made-up speeds, real masses and real reach. For a disc that is truly inside, the action (canonical, reach 200 kpc, program two) asks for speeds 0.23 dex too low, a factor 1.7, below 1e9 Msun, already at 1 to 3 kpc. The share of made-up Virgos in which the law, if true, beats the action by the old line (ln odds 4.5):

| curves | against KIND, needed for RULED OUT | against PLAIN, needed for HARD PRESSED | corrected, with measured noise |
|---|---|---|---|
| line widths, as read on the page before | about 0.5 | nearly always | unchanged |
| Rubin, 28 discs | 0 to 0.15 | 0.56 to 0.84 | **0 and 0.02** |
| Rubin and VIVA, 34 discs | 0.20 to 0.65 | 0.86 to 0.97 | not worked out |
| **hydrogen maps of all 55** | 0.83 to 0.97 | 0.99 to 1 | **0.30 to 0.72 and 0.85 to 0.97** |

The two numbers are for a scatter of 0.09 and 0.06 dex between the law and a good curve. **That scatter is my assumption;** it would have to be measured on discs outside Virgo first. The action's loss inside 2 kpc is taken as at 2 kpc, where the programs stop.

**So Rubin's curves can neither confirm HARD PRESSED nor rule the action out** (corrected; first I wrote that they could check HARD PRESSED). They have one real advantage: they show whether a disc turns in order or is torn, which a line width hides.

## Limits

- The search covers what the web, arXiv and VizieR show. The CDS name service and its main catalogue search did not answer today, so a small table could be missed.
- Rubin's reach comes from the plots' own axes. Checked on one galaxy outside our list: NGC 4374 ends at 4 arcsec, as its table says.
- KIND and PLAIN, where a disc sits along the line of sight, stay assumptions. Curves do not cure that.

## Files

`match.py`, `reach.py`, `rows.py`, `extra.py`, `sharp.py`. The arXiv source and the name lists stay outside the repository.
