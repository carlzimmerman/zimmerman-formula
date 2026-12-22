# WFI4 departures

1. The rehearsal led to `AMENDMENT_A1.md` (star-mass scale, number per volume, lost neighbours). Committed before the fresh sky was read.
2. The criteria speak of 8,796 companions; on the repaired mass scale there are 8,054, of blue hosts 880 instead of 697.
3. The classes with fewer than 21 pairs give no speed; none is that small in the fresh sky.
4. Errors of the weighted mean use weights fixed from the full samples; the chi-square of the nine classes takes them as independent.
5. The programs before the amendment are kept as `wfi4_lib_first.py` and `wfi4_run_first.py`.
6. `wfi4_after.py`, `wfi4_after2.py` and `wfi4_blue.py` are post hoc.
7. The star-mass grid of the law ends at 1.15 and 9. "Needed" at an edge means at or beyond it.
8. The criteria do not say whether errors of the law's distance are counted on the ratio or on its logarithm. Ours uses the logarithm, the blind program the ratio. Ours passes the line both ways, the blind one neither on alt.
9. The second program read the rules page, `AMENDMENT_A1.md` and places-only outputs. Its first run on the fresh sky, under the first rules, was finished before it read the amendment (f 0.87 +- 0.03). It had one-line summaries of WFI1 to WFI3 in view, no number of the fresh sky.
10. Paths in `second_program/` were shortened for the repository.
