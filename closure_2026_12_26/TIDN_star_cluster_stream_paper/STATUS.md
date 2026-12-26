# TIDN: the paper on the drift of leaving stars in star clusters (TID1)

**DRAFT of 26 December 2026. NOT published, NOT pushed.** It goes public only on Carl's own word. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. A blind writer of any test on star clusters must not open this folder: it holds TID1's numbers.

What it says, in short: put together, the stars of 664 clusters move apart along the line to the Galaxy's centre and not along the turning of the disc (difference 13.4 +- 2.2 and 14.5 +- 2.4 km/s per kpc in two programs), as Newton's gravity and the Galaxy's tide ask, to within a factor of two. The law of galaxies, if a weak pull alone switched it on, would leave no such drift: it does not hold inside star clusters, unless an outside pull counts, as in MOND. No win for halos, and none for our own form of gravity: both expect it.

- `star_cluster_stream_2026.tex` / `.pdf`: the paper. Built with `SOURCE_DATE_EPOCH=1798243200 tectonic`.
- `tidn_check.py`: the paper's numbers against the stored outputs (exit 0 only if all hold), and a list of the numbers no line covers.
- `tidn_hand.py`: the formulas of section 1 and the sizes of errors, by hand.
- `tidn_slopes.py`: the plain slopes, the counts, other choices of clusters, what other pulls ask. After TID1's reading; no vote.
- `tidn_pull.py`, `tidn_blur.py`: how well other pulls fit cluster by cluster; what wrong sizes and masses do. No vote.
- `tidn_figures.py`: the two figures, from stored outputs.
- What the slope is made of stands with the test itself: `../TID1_does_the_tide_move_small_star_clusters/AFTER/after_who.py`.

## What the review of the first text changed
An independent reader went through it with their own code. The direction, the numbers and the verdict on the galaxies' law stood. These did not, and each was checked in our own files before it was mended:
- **"A cluster that merely turns has slope zero"** holds only for round ones. The speeds are measured against the fixed sky, and a long, leaning cluster that turns with the Galaxy shows a slope. We found it at the same time as the reader. Section 2 now says what the slope is made of; the title says "spread" and no longer "leave".
- **A weaker limit was left out:** cluster by cluster, four times Newton's pull fits worse by only 1 error; only the plain slopes put it 4 errors off.
- **The word NOT THE TIDE'S** for the pattern of the speeds was not named, nor the size of that failure.
- "Within a factor of two" is true for all clusters together, not for the first program's weaker halves.
- The report's authors also say that the stars they measure are shielded inside the tidal radius. Now told, and answered.
- Clusters that come apart for another reason were not modelled. Now said.
