# TID2, second program: what to do

You write a program of your own that answers the question of `FROZEN_CRITERIA.md`, and you give words 1, 2, 3 and the control by its lines, plus the pull that the shapes ask for.

**Stay blind.** Until your numbers are fixed and written down, do not open: `KNOWN_BEFORE.md`; any `tid2_*.py`, `*.out`, `*.json` in this folder; `_external_data/tid2/`; the paper folder `TIDN_star_cluster_stream_paper/`; the pages named RESULT.md of TID1 and TID2; git's log or diffs of this day; notes in anybody's memory folder. You may read: this page, `FROZEN_CRITERIA.md`, the folder `../TID1_does_the_tide_move_small_star_clusters/BLIND/` (programs of an earlier blind writer, with made-up clusters in `_external_data/tid1_blind/`; use what you like of them, check what you use), and the raw lists.

**The raw lists.** `_external_data/ocl3/clusters.parquet` and `members.parquet` (CCATS 26.1: clusters and members with Gaia DR4), and the table of Hunt and Reffert 2024 with masses `MassJ`, tidal radii `rJpc`, half-star radii `r50Jpc`, ages `logAge50`, distances. `BLIND/sample.py` shows how the earlier writer joined them. Same clusters as in the rules: type `o` in both lists, not split or merged, joined by name, distances alike within 20 per cent, older than 100 million years, 20 or more listed members inside the tidal radius on the sky. **The clusters that vote are those NOT in this list of 664 numbers:** `NOT_VOTING.txt` (their `id`). Count what you get; the first program finds 1,696 that vote. A difference of a few is no matter.

**Your own choices.** The measure of shape (say why it is a good one before you use it on real stars), the made-up clusters, how you lay a real one beside them, the fit. The words need: F with nothing free and with a constant free, the range under the changes of word 2, the three marks, the control T.

**Mind these.** They are about the asking, not about any result.
- The list that votes holds clusters heavier than the earlier library: the middle one has 480 suns, one in six more than 1,700. Heavy clusters have had less time to settle, so mass can matter.
- They lie from 5.5 to 13 kiloparsecs from the Galaxy's centre and up to several hundred parsecs from the disc's middle. The disc's squeeze against the stretch is not the same everywhere: use a sensible model of the disc's density, falling outward and upward.
- They are far: mostly stars heavier than 0.7 to 1.2 suns are listed.
- With 20 to 60 stars, finding the middle from the same stars changes the shape a little. Ask with the same number of stars.
- The computer has a graphics chip that python can use through `mlx` (`mx.fast.metal_kernel`); a full star-by-star sum over 5,000 stars takes about a millisecond there. Other people's programs are using the processor: stay at 4 processes of your own, run with `nice -n 8`, use `python3 -B`, let a step finish in a few minutes, keep big files in `_external_data/tid2_blind/`. Never stop a program that you did not start.

**Before you open the real shapes:** try your whole chain on made-up skies (at least six with Newton and the tide, six with the law, three of clusters drawn out along the disc from birth with the law inside), and write down whether the words come out right. Then write `BLIND/FROZEN_PROGRAMS.txt` with the sha256 of your programs. Then read once.

**Deliver** in `BLIND/`: your programs, their outputs, and `REPORT.md`: the numbers, the words by the lines, what surprised you, what could be wrong with the test itself. Try to break the result: at least three attacks of your own choice. Plain language, short sentences. No git commands that write. No home paths and no names of persons in any file.
