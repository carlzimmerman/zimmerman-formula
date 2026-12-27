# TID3, second program: what to do

You write a program of your own that answers the question of `FROZEN_CRITERIA.md`, and you give words 1 and 2 and the control by its lines.

**Stay blind.** Until your numbers are fixed and written down, do not open: `KNOWN_BEFORE.md`, any `tid3_*.py`, `*.out`, `*.json` in this folder; any `tid2_*.py`, `*.out`, `*.json`, `KNOWN_BEFORE.md`, `ADDENDUM*`, `RESULT.md` in `../TID2_the_shape_of_star_clusters/`; `_external_data/tid2/` and `_external_data/tid3/`; the paper folder `TIDN_star_cluster_stream_paper/`; git's log or diffs of this day; notes in anybody's memory folder. You may use everything that you yourself made for TID2 (its folder `BLIND/`, `_external_data/tid2_blind/`), and the raw lists.

**What is new.** Only the pull between the stars and what follows from it.

- AQUAL with a strong outside pull (Bekenstein and Milgrom 1984; the closed form is in Banik and Zhao, arXiv 1509.08457): the potential of one star is -G m / (mu sqrt(1+L)) / sqrt(x^2/(1+L) + y^2 + z^2), x along the line to the Galaxy's centre, mu = g/(a0+g) at the outside pull g, L = dln mu / dln g there. At the Sun's distance g is Omega^2 R0 with Oort's numbers (27.2 km/s per kpc, 8.178 kpc): 2.09 a0 on canonical (a0 = 9.3603e-11), 1.73 a0 on alt (1.1312e-10). Derive or check the closed form yourself before you use it.
- QUMOND (Milgrom 2010), if you have time: -G m nu / r (1 + K/2 (y^2+z^2)/r^2), K = dln nu / dln g_Newton.
- The tide, the turning and the disc's squeeze stay as they were.
- Births: at least two kinds, one in balance with the uneven pull (drawn out by sqrt(1+L) from the start), one round.
- Farther from the Galaxy's centre the outside pull is weaker and L larger. Scale the asked difference at each cluster accordingly.

**What to read.** All clusters older than 100 million years with 20 or more listed stars inside the tidal radius (about 2,360; here the 664 of `NOT_VOTING.txt` vote too). In each: how the stars of the heart (within a quarter of the tidal radius of the middle) and of the middle ring (a quarter to a half) lie about the middle, along the disc against across it. Your own measure is welcome if it speaks of the heart. Then the fits of the rules: K, which votes, and B, which guards it. U = 0 is Newton, U = 1 MOND with the outside pull.

**Mind these.** They are about the asking, not about any result.
- In K anything that flattens every heart along the disc would speak for MOND, and anything that rounds it for Newton. In B only the changes from cluster to cluster count: seen from the side the stretch shows most, seen end on least.
- Lists that lose the thin edge of flat clusters make them look flatter, more so from the side. Without the free share a fit takes that for a stretch. Show on made-up skies that yours does not.
- With 5 to 30 stars in the heart, finding the middle from the same stars and counting by rings changes the shape. Ask with the same numbers of stars.
- Your own made-up clusters are few, and their hearts have noise of their own. Work out how much of an error that puts on U, and count it.
- Take the centre in a way that does not favour one direction.
- The graphics chip is shared: one job at a time. Processor: at most 4 processes of your own, `nice -n 8`, `python3 -B`, steps of a few minutes, big files in `_external_data/tid3_blind/`. Never stop a program that you did not start.

**Before you open the real hearts:** run your whole chain on made-up skies (at least five with Newton, five with the uneven pull), and write down whether the words come out right and how large the error of U is. Then write `BLIND/FROZEN_PROGRAMS.txt` with the sha256 of your programs. Then read once.

**Deliver** in `BLIND/` of this folder: your programs, their outputs, and `REPORT.md`: U and its error in K and B for each set of made-up clusters, the words by the lines, the control, the shapes of hearts and middle rings against the direction of view, the FRAGILE list, what surprised you, what could be wrong with the test itself. Try to break the result: at least three attacks of your own choice. Plain language, short sentences. No git commands that write. No home paths and no names of persons in any file.
