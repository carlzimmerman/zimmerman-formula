# SKX1: do the findings on Skydex hold up, and does any of them help our theory?

2026-12-22. State of the site: 2,008 pages, 780 follow-ups, 47 waiting requests, 249 finders (commit 7984b8e875). Sample rules: `CRITERIA_SAMPLE.md` (7a8b546e33, before any sampled page was checked). Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED.

**Most findings are legitimate; nothing there completes the theory.**

## Do they hold up?

**Random sample.** 42 of 1,659 pages with a positive claim. 29 could be tested with public databases:

| word | pages | of the 29 |
|---|---|---|
| holds up | 22, and 1 that holds but was known before | 79 per cent (62 to 90) |
| overstated | 5 | 17 per cent (8 to 35) |
| wrong | 1 | 3 per cent (1 to 17) |
| not checkable (images or light curves needed) | 13 | not counted |

"Holds up" means the object and the central numbers are real and the wording is fair. For a candidate it means it is a fair candidate, not that it is what it might be. All verdicts: `sample_table.tsv`.

**Whole site.**
- Gaia number against stated position: 913 of 932 agree. Three of the 19 others name a neighbour on purpose; the other 16 cover many objects or fields and were not opened one by one.
- Orbital period against Gaia DR4: 229 of 261 within 1 per cent.
- Planet pages: 65 name a TESS candidate, none is a false positive in NASA's table. Almost all "confirmations" are still candidates there.
- Follow-ups by others: 507 on 318 pages, so about 84 per cent of pages have never been checked by anybody else. Roughly, more than half support, about a fifth weaken.
- Our own two star lists had 134 of 262 and 56 of 98 stars that were known before; corrections are sent.

**Usual faults.** "First" or "in no catalogue" claimed without a full search (ours too), and chance matches not counted.

## Does anything help the theory?

No page derives kappa, gives a field equation for the law or closes a gate. What bears on us:

- **Wide binaries: five measurements by four people, all plain Newton.** Speed ratio or strength 0.986 +- 0.045 (1,554 pairs), 1.039 +- 0.046 (4,120), 0.992 (0.969 to 1.018, 23,288), two more consistent with no effect (2,973 and 9,526). In one of them the ratio falls from 1.18 to 1.04 as hidden third stars are cut. That fits our cutoff, which makes such pairs Newtonian; it gives no evidence for the law over Newton, and it hints that our own 1.14 +- 0.06 comes from hidden third stars. Partly the same stars, not peer reviewed. G2 and G15 unchanged.
- **Starless hydrogen clouds** led to two lanes: SCL1 (too few to judge) and RLH1 (the cleanest one may need no halo; no word).
- **The Sun's acceleration:** a page argues ESA's error is 2.3 to 2.7 times too small. Our note already uses our own larger error.
- **Light bending at Uranus and Neptune** (waiting): 0.83 +- 0.14 of general relativity, no conflict; our theory gives the same as general relativity there.
- The clusters' missing mass, the red lenses and kappa: nothing.

## Side result about our own lists

Gaia DR4 publishes a parallax bias (about -0.06 mas, to be subtracted). Our two companion lists did not use it. Applied, distances shrink by about 1 per cent and six of 448 companions change group, all towards slower: nothing published is undermined (`parallax_bias_our_lists.out`; mass scaled by brightness, a rough rule). For the distant dark-companion candidates on Skydex it matters more: companion masses from uncorrected parallaxes come out about a tenth too high (for example 1.77 to 1.59 suns for Gaia DR4 585288662443369344).

## How far to trust this

Three AI checkers judged 14 pages each. We rechecked by hand: five pages drawn at random and judged before their verdicts were read (two the same; for one a server did not answer us; for one the checker went further than we did, and we agree after reading why; the fifth, ELG-15, we called overstated from its headline, but the page corrects itself further down, which the rules count for it), the "wrong" page (DESI's own table and a 2019 list confirm it), and the closest calls. SIMBAD was down all day. Page names were all read except 182 that are bare numbers; about 600 headlines and the pages bearing on gravity were read, not every page in full.

Files: `sample_table.tsv`, `sample_count.out`, `parallax_bias_our_lists.out`, `skx1_draw.py`, `scripts/` (first argument: the sweep folder; they only read).
