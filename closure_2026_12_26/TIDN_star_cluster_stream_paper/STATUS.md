# TIDN: the paper on star clusters in the Galaxy's tide (TID1, TID2, TID3)

**DRAFT 2 of 26 December 2026. NOT published, NOT pushed.** It goes public only on Carl's own word. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. A blind writer of any test on star clusters must not open this folder.

What it says, in short:
- **Drift (TID1), both programs.** In 664 near clusters the stars move apart along the line to the Galaxy's centre and not along the turning of the disc (13.4 +- 2.2 and 14.5 +- 2.4 km/s per kpc), as Newton's gravity and the tide ask to within a factor of two. The galaxies' law, if a weak pull alone switched it on, would hold these stars. It is ruled out as a law for every weak pull. This verdict rests on the drift alone.
- **Shapes (TID2), the word is CANNOT TELL.** In 2,360 clusters, 1,696 of them never looked at before, both programs see flat outer parts, drawn out along the disc. The first says NEWTON'S TIDE, the second CANNOT TELL, and by the rules the weaker word counts. Afterwards the same fit was put to both, with a free share of one flattening common to all clusters: both read 0.65 (+- 0.08 and +- 0.10), and made-up skies of Newton about 0.8. So both see the tide's pattern, somewhere between half and all of what is asked. The common part is larger than expected; why is not known. No vote; the word stays.
- **Hearts (TID3).** MOND's outside pull, in its two best-known field theories, would draw out the hearts of the clusters by about 15 per cent. Both programs say NOT STRETCHED and ROUND AS NEWTON SAYS (U = 0.16 +- 0.11 and 0.21 +- 0.08; 0 is Newton, 1 is MOND). FRAGILE: in the second program two of 20 changes turn the first word into CANNOT TELL (few stars; the middle ring alone), and five turn the second into NOT NEWTON'S EITHER. By made-up skies MOND lies 4 to 6 scatters away in the first program, 9 and 3.5 errors in the second. Loose clusters cannot tell. A law that switches off faster than galaxies suggest, and MOND as changed inertia, are not excluded.
- No win for halos, and none for our own form: both have plain Newton inside star clusters.

Files:
- `star_cluster_stream_2026.tex` / `.pdf`: the paper. Built with `SOURCE_DATE_EPOCH=1798243200 tectonic`.
- `tidn_check.py`: the paper's numbers against the stored outputs of TID1, TID2 and TID3 (exit 0 only if all hold), and a list of the numbers no line covers. `TIDN_TEX=<file>` checks another text.
- `tidn_figures.py`: the figures, from stored outputs. Figure 1 is `tidn_fig1.pdf` (drift), figure 2 `tidn_fig3.pdf` (shapes), figure 3 `tidn_fig4.pdf` (hearts); `tidn_fig2.pdf` was in draft 1 only.
- `tidn_hand.py`: the formulas of section 1 and the sizes of errors, by hand.
- `tidn_slopes.py`: the plain slopes, the counts, other choices of clusters, what other pulls ask. After TID1's reading; no vote.
- `tidn_pull.py`, `tidn_blur.py`: how well other pulls fit cluster by cluster; what wrong sizes and masses do. No vote.
- `tidn_side.py`: the clusters seen from the side against every case of MOND, and which clusters are the loosest. No vote.
- `tidn_frames.py`: how much of the disc's own pattern shows from other axes of the sky (ecliptic, equator). No vote.
- `READER2/`: the independent reader's four reports on draft 2, with their own programs.
- What the slope is made of stands with the test itself: `../TID1_does_the_tide_move_small_star_clusters/AFTER/after_who.py`.

## What the review of draft 1 changed
An independent reader went through it with their own code. The direction, the numbers and the verdict on the galaxies' law stood. These did not, and each was checked in our own files before it was mended:
- **"A cluster that merely turns has slope zero"** holds only for round ones. The speeds are measured against the fixed sky, and a long, leaning cluster that turns with the Galaxy shows a slope.
- **A weaker limit was left out:** cluster by cluster, four times Newton's pull fits worse by only 1 error; only the plain slopes put it 4 errors off.
- **The word NOT THE TIDE'S** for the pattern of the speeds was not named.
- "Within a factor of two" is true for all clusters together, not for the first program's weaker halves.
- The authors of the report on star clusters also say that the stars they measure are shielded inside the tidal radius. Now told, and answered.
- Clusters that come apart for another reason were not modelled. Now said.

## What the review of draft 2 changed
The same independent reader went through draft 2 with their own code and the raw lists (`READER2/REPORT.md`). The physics, the pull of MOND's outside field and the numbers stood. Mended:
- **"7 to 8 errors away from MOND" was too strong.** That is the error of the fit. Made-up skies scatter more, and by them it is 3 to 5. Only 5 of 16 MOND skies were called STRETCHED at all. Now told.
- **"The hearts are round"** was wrong as worded: 0.015 +- 0.002 is not round. Now: hardly more drawn out than Newton asks.
- **A quoted paper was misread.** The 74 per cent of Hu, Zhang and Esamdin (2021) speaks of motions, not of shapes on the sky. Mended here and in TID2's page of results.
- **Clusters heavier than any made-up one** hold half of the stars in hearts. Tested without them: no change.
- **With nothing free in both rings** the reading is 0.2 to 0.4, not 0.16. Now told.
- **A slower-switching ("standard") law** is not excluded by the scatter of made-up skies. Now told.
- **That the hearts would say Newton was partly known** before the rules were written. Now told.
- **The swing of a cluster through the disc** was not in the made-up clusters. Tested: no change.

A second look at the mended text (`READER2/REPORT_2.md`) said: it may go out as a preprint once four things are mended. All were, with the smaller points:
- **The title** claimed the shapes and the hearts too. It now speaks of the drift alone.
- **"The shapes do not settle that the tide makes them. The motions do."** was a wrong step. The drift shows how stars move, not what flattens the clusters. Out, here and in TID2's page of results.
- **One curve of lost stars closes only about two thirds of the gap** between the two programs. The reader's own test pointed to the rest: a flattening that is the same in all clusters, which a free constant does not take out. We ran it in both programs, on made-up skies and on the clusters without a vote (`../TID2_the_shape_of_star_clusters/tid2_common.py`), and the two agree there. Now told, with "we trust the first reading more" taken out.
- **"What passes is a theory that turns into plain Newton"** was too strong: MOND with a faster switch, or as a change of inertia, passes too. Now told.
- **MOND's side of the made-up skies** was told too kindly to us. Ninety-six more skies were made (`../TID3_does_the_outside_pull_stretch_star_clusters/tid3_more_skies.py`), and the text gives the strength by their scatter. The point seen from the side, which stands between the two answers, is named in the text.
- **Stray stars** and **lopsided clusters**, a second mark of MOND's outside pull that we did not test, are now named; so is that F of the drift and F of the shapes are two different scales.
- Seven sentences that an untrained reader could not follow were written again.

A third, short look at the new passages (`READER2/REPORT_3.md`, `r3_share.py`) found five more points, all mended:
- **"About two thirds of the strength asked"** was too definite. Set against made-up skies of Newton in the same fit it is 0.8 of what is asked, and about half with four more free terms. Now: between about half and all.
- **The size of the common flattening** was not printed. Now it is, beside that of made-up skies.
- **"The word rests on the other two thirds"** (hearts) was wrong. Only the most compact third of the clusters decides; the middle and the loosest third cannot tell. Now told, with the clusters whose own pull is weakest.
- **The free share of the common flattening** in the hearts does not hide MOND's mark (the reader put the mark in and the fit found it), but its low reading is not closer to Newton than the vote. Now told.
- "8 and 7 errors above the law" falls to 3 and 4 with four more free terms. Now told.

A fourth look at the passages on the second program for the hearts (`READER2/REPORT_4.md`, `r4_hearts.py`) found no fault in that program and let both words stand. Mended:
- **"What is left does not follow MOND's pattern"** was too much: it rested on one deal of the cards. Forty deals (`tid3_second.py`) cannot tell a fifth of MOND's pattern from none. Now told.
- **The middle ring alone** was read with a free level in the first program and without in the second. Now told.
- **The law that switches off faster** lies only 1.5 errors away in the second program, for clusters born round. Now told, with the guard's smaller distances and with what turns the second word.
- One of its points does not hold: that noise in what MOND asks makes the reading 0.06 to 0.09 too small. Its test used the same Newton shapes on both sides. On shapes with a known answer that way reads too high; with separate ones the reading is 0.16 to 0.22 (`tid3_second.py`, `tid3_crossed.py`).
