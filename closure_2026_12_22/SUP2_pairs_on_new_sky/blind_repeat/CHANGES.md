# Changes after the first freeze

Made before any tangential signal of real pairs was computed or printed by this program.

- `run_final.sh` takes a word: `early` (blocks on disk now, no END line needed, writes `final_early.*`) or `full`
  (needs the END line, writes `final_real.*`). Each reading refuses if its json exists. Both use the same code.
- `s2_sources.py`: shapes are kept by place, not by file name (within 3 degrees of a lone DESI galaxy or pair). It stops
  if an NSIDE 64 cell is on disk twice. Up to 20 border rows that fall in the next cell by rounding are allowed.
  The blocks used are listed in `final_*_blocks.txt`.
- Blocks are now stored as int32; they are divided by 1e5, 1e5, 1e4, 1e4, 1e2, 1. Older float64 blocks still read.
- The mask is made from the cells on disk, as before. The 75 per cent coverage rule is the same.
- `final.py` also prints Q from g1 alone and from g2 alone, for information.
- At most 3 threads, nice 10. The tables keep right ascension and declination in double precision, all else in
  single. `run_final.sh` deletes the shape tables when it ends.
- Selection, matching, random points, stacking, weights and errors are not changed. On turned shapes the old and the new
  code give the same numbers.
- The computer restarted during this work. All checks but part C were run again after it. Part C (noise skies) was stopped,
  because the machine was too loaded; its passed run of 60 skies is from the code before these changes. It now prints one
  line for each sky.
