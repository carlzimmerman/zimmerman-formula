# TIDN: the paper on star clusters in the Galaxy's tide (TID1, TID2, TID3, TID4)

**VERSION 1.0, PUBLISHED on Zenodo by Carl's decision, 27 December 2026: doi:10.5281/zenodo.25686331, a new standalone record, CC BY 4.0.** Receipt: `TIDN_record.json`; all three files read back from the public page are the same bytes as ours. A correction would be a new version of this record and needs its own yes. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. A blind writer of any test on star clusters must not open this folder.

What it says, in short (first program with the right sign where the paper prints it; second program after the comma):
- **Drift (TID1), both programs.** In 664 near clusters the stars move apart along the line to the Galaxy's centre and not measurably along the turning of the disc (13.4 +- 2.2, 14.5 +- 2.4 km/s per kpc), as Newton's gravity and the tide ask to within about a factor of two. The galaxies' law, if a weak pull alone switched it on, would hold these stars. It is ruled out as a law for every weak pull. This verdict rests on the drift alone.
- **Shapes (TID2), the word is CANNOT TELL.** In 2,360 clusters, 1,696 of them never looked at before, both programs see flat outer parts, drawn out along the disc. The first says NEWTON'S TIDE, the second CANNOT TELL, and by the rules the weaker word counts. In a later look, without a vote, both see the tide's pattern, somewhere between about 40 per cent and all of what is asked. A part common to all clusters is larger than expected; why is not known.
- **Hearts (TID3).** MOND's outside pull, in its two best-known field theories, would draw out the hearts of the clusters by about 15 per cent. Both programs say NOT STRETCHED and ROUND AS NEWTON SAYS (U = 0.10 +- 0.10, 0.21 +- 0.08; 0 is Newton, 1 is MOND). FRAGILE, by the second program. Clusters with few stars and loose clusters cannot tell when taken alone. A law that switches off faster than galaxies suggest, and MOND as changed inertia, are not excluded.
- No win for halos, and none for our own form: both have plain Newton inside star clusters.

Files:
- `star_cluster_stream_2026.tex` / `.pdf`: the paper, 13 pages. Built with `SOURCE_DATE_EPOCH=1798329600 tectonic`.
- `tidn_check.py`: the paper's numbers against the stored outputs of TID1 to TID4 (exit 0 only if all hold), and a list of the numbers no line covers. `TIDN_TEX=<file>` checks another text.
- `tidn_store.py` -> `tidn_store.json`, `.npz`: the little that the check and the figures need from the large files outside git.
- `tidn_figures.py`: figure 1 `tidn_fig1.pdf` (drift), figure 2 `tidn_fig2.pdf` (shapes), figure 3 `tidn_fig3.pdf` (hearts).
- `lean/`: the proofs (nine files, 126 statements), `build.py`, `build.out` (ACCEPTED), `READER/` and `READER_2/`: two independent readers of the proofs.
- `tidn_hand.py`: the formulas of section 1 and the sizes of errors, by hand. `tidn_slopes.py`: the plain slopes, the counts, other choices of clusters. `tidn_pull.py`, `tidn_blur.py`: how well other pulls fit cluster by cluster; what wrong sizes and masses do. `tidn_side.py`: the clusters seen from the side against every case of MOND. `tidn_frames.py`: how much of the disc's pattern shows from other axes of the sky. No votes.
- `READER2/`: the independent reader's four reports on draft 2. `LAST_REVIEW/`: a last reader's report on the text before version 1.0, with programs of its own.
- For Zenodo: `CARLS_DECISION_TIDN_ZENODO.md`; `archive_files/` (README, checks, `readings.py`), `build_archive.py` -> `TIDN_archive_2026.zip`; `build_asked.py` -> `TIDN_asked_2026.zip` (too large for this repository, on the Zenodo page; checksum in `build_asked.out`); `make_zenodo_text.py` -> `TIDN.zenodo.json`; `TIDN_publish.py`: the kit that sent it, once; since the receipt is there it refuses to do so again.
- What the slope is made of stands with the test itself: `../TID1_does_the_tide_move_small_star_clusters/AFTER/after_who.py`.

## What version 1.0 changed
- **A wrong sign of ours, found while writing the proofs:** the squeeze of the disc was 7 per cent too weak in the first programs. Everything that hangs on it was read again (`../TID4_the_right_sign_in_the_squeeze/`). No word changes. The second program for the drift leaves the same small part of the squeeze out (3 per cent too weak). With it put in, that program reads F = 1.41 +- 0.16 instead of 1.30 +- 0.14: close to the line of 1.45, the word stays. Two sets of its made-up clusters differ by about 0.09 by chance alone.
- **The last review** (`LAST_REVIEW/REPORT.md`): the drift is measured against the fixed sky, and in a frame that turns with the clusters it looks different; stars that nothing ever held would drift along the same line; its test with a finder of its own; "about 200 times" instead of "100 to 250 times". All in the text.
- **The proofs** led to three exacter statements: where the doors stand, what holds a star back by the law, and that a balanced cluster in the first of MOND's field theories is drawn out in its middle as at its edge.
- **Every number of the text was changed one at a time** (last digit by one) to see whether `tidn_check.py` notices: 722 of 792. That found one wrong value: the law's simpler made-up clusters come out 19 per cent too round, not 18.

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
