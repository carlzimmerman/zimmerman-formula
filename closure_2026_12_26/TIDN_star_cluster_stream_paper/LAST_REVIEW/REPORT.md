# Last review of the paper on star clusters in the Galaxy's tide

Read: the paper, TID1 (rules, result, programs, second program), TID2 and TID3 (results; rules in part), the paper's own programs and outputs. My first list (`own_list.txt`) was written before `READER2/` was opened. Programs here: `l_*.py`, outputs `l_*.out`. All of this was made after the results were known.

**Verdict: may go out after small changes. Points 1 and 2 must be mended first; they need words, no new reading.** The main reading is right: my own slopes from the star lists give the same drift.

## What I checked by calculation

| check | result (first less second direction, km/s per kpc) | program |
|---|---|---|
| own slopes, 664 clusters, 72,250 stars | 13.1 +- 2.1 (paper 13.4 +- 2.2); l less b slopes 17.8 +- 3.4 | `l_real` |
| speeds dealt again among the stars of each cluster | -0.8 +- 1.7 | `l_real` |
| free dipole on the sky; free term in line-of-sight speed over distance | 12.4 +- 2.1; 13.0 +- 2.1 | `l_real` |
| membership over 0.9; speed errors under 0.06 | 12.7 +- 2.6; 14.3 +- 3.1 | `l_real` |
| **finder run on made-up skies**, round clusters without drift | found less true members, same clusters: -0.6 +- 0.5 | `l_finder` |
| the same with the lane's Newton clusters | true 9.7 +- 1.5, found 9.3 +- 1.5 | `l_finder` |
| Newton library, fixed sky against turning frame | all stars +23.4 against -3.4; stars inside the tidal radius +14.0 against +11.1 | `l_turn` |
| groups that nothing holds, in the tide | middle +34, across the line about 0 | `l_free` |
| the catalogue's surest bound clusters | 11.1 +- 2.9 (244 clusters); bound and compact 8.5 +- 2.4 (264) | `l_bound` |

Limits. The finder is HDBSCAN on places, motions and parallax in a simple disc field, not the catalogue's own new algorithm; about 16 in 100 found stars were strays; about 480 to 640 clusters were found. The `l_turn` numbers are over the library, not matched to the real clusters.

## Points, most severe first

**1. The paper does not say that its drift depends on the frame. Sure; calculated, and it stands in the authors' own files.** Section 1 explains the doors in a frame that turns with the cluster. Section 2 measures against the fixed sky. In the turning frame the made-up stars taken together go out alike in both directions: the authors' `after_who.out` gives +5.5 and +6.3 (first program), +4.9 and +4.9 (second), against +15.2 and -4.2, +11.0 and -1.8 on the fixed sky. So over all stars the whole difference comes from the turning of a long, leaning cluster with its tails. Only the stars still inside go out along the line in either frame. TID1's page of results says this; the paper only says that the slope "does not show by itself through which door they went". A specialist finds this at once and will call the title and the bold sentence misleading.
Add in section 2 after "through which door they went": *"The drift is measured against the fixed sky. In a frame that turns with the cluster the made-up stars, taken together, move apart equally fast along the line to the centre and along the turning. The difference that we read comes from the lost stars trailing off in a slanted line, which turns with the Galaxy. Only the stars still inside the tidal radius move out along the line to the centre in both frames."*
In plain words, after the bold sentence: *"This is how it looks against the fixed sky; seen by someone turning with the cluster, the stars leave in a slanted line."*
The verdict on the law is not touched, since its made-up clusters were read in the same frame.

**2. A rival is not excluded or named clearly: stars that were never held. Sure of the effect, by calculation; I think it does not carry the result.** Stars born together and held by nothing, drifting freely in the tide, show a drift along the same line and none across it, about three times the one read. So the drift says that stars are loose. It does not by itself say that Newton's pull failed to hold them. Lists that are partly dissolved groups, or clusters with loose brothers in front and behind, would show it under other laws too. Section 7 has only "Nor did we model clusters that come apart for another reason."
Against it: the 244 clusters that the catalogue calls bound most surely (over 0.999) give 11.1 +- 2.9, the bound and compact ones 8.5 +- 2.4.
Replace the sentence by: *"Clusters that come apart for another reason we did not model. Stars that nothing ever held would drift along the same line, and faster. So lists that are partly dissolved groups could make a part of the drift. The drift is still there, at 11 +- 3, in the 244 clusters that the catalogue calls bound most surely."*

**3. "How the members were picked was not tested. We do not know a way in which picking could make a drift along this line" can now be stronger.** *"In a check by our last reader, round clusters without a drift were put into a made-up disc of stars and found again by a common finder. The finding changed the difference by -0.6 +- 0.5. This was not the finder of the catalogue."* There is also a reason: a finder takes stars in a narrow window of motion, and strays from such a window carry hardly any pattern of their own.

**4. "At the edge of these clusters the pull is 100 to 250 times below ..." is wrong as a range for "these clusters". Calculated.** For the 664 clusters the middle is 181 and 218; 5 to 95 in 100 lie at 89 to 293 and 108 to 354. Only 75 and 61 in 100 lie between 100 and 250. It is said in plain words and in "What it means". Write: *"about 200 times below (between 90 and 350 for nearly all)"*.

**5. "Ours swell by some 0.3 per cent in a million years" does not agree with Table 1. Calculated.** The table's three slopes average (12.1 - 1.3 + 3.3)/3 = 4.7, which is 0.5 per cent. 0.3 is the free growth left after the drift is taken out (2.6 and 3.0). Write: *"Ours swell by some 0.5 per cent in a million years, averaged over the three directions."*

**6. "To within a factor of two, and no better" is a middle value and not a bound. Files.** The second program reads 14.5 +- 2.4 where its skies give 7.6 (5.1 to 9.2): 1.9 times, with 2.2 inside one error. Write *"to within about a factor of two"* in all places. In section 2: *"about a factor of two; the second program's error reaches beyond it"*.

**7. "The real clusters lie 4 and 5 of these scatters higher" rests on five and on three skies. Files.** A scatter from three skies is hardly known. Add: *"(from five and three skies, so these figures are rough)"*. The 400 mixed skies are the better support and could be named here.

**8. MOND section and law: the two values of a0 are not explained, and the usual one is not named. Sure; thought.** A specialist expects 1.2e-10 and will ask whether smaller values were picked. Add at equation (2): *"These are the two values that our programme uses. The usual one is 12; with it MOND would ask for a slightly larger stretch, so our choice does not work against MOND."* (With this law it gives 17 per cent; the paper has 14 to 17.)

**9. MOND, how fast clusters dissolve. Abstract read.** The paper says that a stronger pull "rounds the clusters and weakens the drift" and quotes Pflamm-Altenburg (2025) for the tails only. The same paper finds that a light cluster dissolves about 25 per cent faster with Milgrom's law than with Newton's. Add in "The two doors": *"They also dissolve about a quarter faster than by Newton. So how strong a drift MOND asks for is less sure than our simple step of a stronger pull says."*

**10. The two sides on the tails are told unevenly. Abstract read, by search.** Kroupa's 8 standard errors against Newton are given; Qin and others claim about 15 against MOND, which is left out. Write: *"A count over 156 clusters finds the two tails alike, by its authors at 15 standard errors against MOND."* Please check the figure in the note itself; I saw only a summary.

**11. Earlier work that is missing.**
- Thomas and others 2018, Astron. Astrophys. 609, A44: star clusters become lopsided through MOND's outside pull, and their streams uneven. The paper cites this effect only "as computed for galaxies in clusters of galaxies". That is too narrow. Write *"as computed for globular clusters [new] and for galaxies in clusters of galaxies"*.
- Wielen 1974 (in *Stars and the Milky Way System*, p. 169): foretold the shape 2.0 : 1.4 : 1.0 with the long axis toward the centre. Seen as quoted by Hu and others 2021. Belongs in "Not new here".
- Li, Pang and Tang 2021 (arXiv 2107.10853): in three clusters the tails in space go with tails in the motions. This is nearest to the drift.
- Kos and others 2026 (arXiv 2605.31439): gas clouds disturb the tails of most clusters. Section 7 says "no gas cloud passes by" without a source.
- Li and others 2026 (Astron. Astrophys. 708, A238): signs of the direction to the centre in the shapes of 1,490 clusters.
- Piatti 2026 is cited for "mostly along the turning". True, but its subject is the tails that do not lie so. Add *"with a good number that do not"*.

**12. The hearts: "clearly less than these theories ask" stands in bold before "fragile". Files.** Only the most compact third decides, and the clusters where MOND's mark should be cleanest cannot tell. The plain words name only the clusters with few stars. Write: *"By our own rules the word is fragile: clusters with few stars, and the loosest clusters, taken alone, cannot tell."*

**13. "The slope out of the disc ... shows no such change."** By my count 114 of 218 spread out of the disc from the side and 129 of 206 end on, the other way round from the drift, at about two errors. Harmless; write *"shows no such drop"*.

## Sentences that a reader without training cannot follow
- "A long one that turns with the Galaxy does not; that belongs to what Newton asks." See point 1.
- "The axis is read with the made-up stretch taken out, but without any made-up drift." Write: *"To find the axis we took out what the clusters' length does, and nothing else."*
- "The real clusters stand 5 and 9 errors above that ... a free share of the common part." Give the lay reader one sentence first: *"We let the fit choose how much of the flattening is the same everywhere."*
- "with 11.3 ...; and Milgrom's second theory", "the guard", "the vote": the words come thick in section 5. Taste; no must.

## Sources
Found, with title, authors and the claim matching: Hunt 2026, Gaia DR4, Huisjes and Hernandez (text read: pockets, leaving them, shielding are told rightly), Armstrong and Tan, Zhao 2026, Piatti 2026, Kroupa 2022 and 2024, Pflamm-Altenburg, Desmond (8.7 and 1.9), Milgrom 2023, Banik and Zhao, Zhao and Tian (450, 1005), Hu 2021 (74 per cent, text read), Oh and Evans (table read), Jadhav, Guilherme-Garcia (14 of 1,237), Qin, Bovy. Hernandez 2026 exists; its Table 12 not seen. Not checked by page: Fukushige and Heggie, Kuepper, Chen 2004, Pang 2021, Kos 2024, Wu 2010 and 2017, Bergond 2001, the older MOND papers.

## Not found
No fault in the tide, the doors, the outside pull or the stretch. No sign that the Sun's motion, perspective, Gaia's large-scale errors, the cut in speed error or strays make the drift.
