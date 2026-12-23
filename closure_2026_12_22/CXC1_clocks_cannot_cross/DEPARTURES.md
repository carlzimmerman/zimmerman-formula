# CXC1 departures and choices

**D1. A wrong clock time on a page.** The head of `AMENDMENT_A1.md` says "about 20:12 EST". That was a guess. It was committed at 20:07:54 (a87af1e8f5); the first voting run started after that commit had finished.

**D2. A fault in the first version of the solver, found before any run.** The inverse Fourier transform lacked one argument and stopped with an error. No number came out of that version.

**D3. The reboot of 19:58.** The computer restarted before the checks "left alone" and "two bodies falling" had ended. Both were run again from the start.

**D4. One check line missed.** A halo with n = 3 and R = 1.0 Mpc on cells of 40 kpc lost 18 per cent of its central column in 1 Gyr (line: 10). Repair in amendment A1: cells of at most 30 kpc for n = 3. The gas alone loses 9 to 15 per cent at its centre in the same time, in clock runs and in runs with bodies alike.

**Choices the frozen page leaves open, fixed in the program before the first voting run**
- X-ray map: gas density squared, summed along the line of sight, smoothed by 30 kpc. Lens map: all mass, smoothed by 50 kpc (frozen).
- For each half the nearest lens peak and the nearest X-ray peak to its central galaxy count. If the map has one peak, both halves get the same one. This is kind to the clock: a peak between the halves counts for both.
- Central galaxies are points without mass that start at the halo centres with the halo's speed. 3,000 more such points per half start with it and are followed too (share within 300 kpc of the central one, printed in the json).
- Read out every 0.01 time units (10 million years), from the time the central galaxies have passed each other until they are 1,050 kpc apart, fall back below 450 kpc, or 1.6 Gyr have gone by.
- Cells: 40 kpc for R = 0.5 Mpc, 45 for 1.0, 50 for 1.5; n = 3: R/30, at most 30, and 35 for R = 1.5.
- The start has both halves whole and round, each at rest in itself, just touching.

**D5. "Before any other run of n = 3 had ended" in amendment A2 was not true.** The run n = 3, R = 0.5, b = 300 had ended at 20:25:46, 59 seconds before that page was written (20:26:45). It had not been looked at. It has no usable time either. The twin n = 3, R = 1.0, b = 0 ended at 20:26:52, after the page was written.

**D6. The faster-start runs began before the commit had finished.** The commit of amendment A2 was started at about 20:26:48 and the first faster run at about 20:27:06, while git was still working on the crowded disk. The page and the program were on disk in their committed form before the first of these runs.

**D7. Controls.** The twin n = 3, R = 0.5, b = 300 has no usable time: its galaxies come 504 kpc apart and the gas of the heavy half stays within 55 kpc of its galaxy. Rule 2 of amendment A2 (faster start) is applied to it too. The grading program counted a twin without a usable time as a failed control; it now needs at least three twins with a reading and every one of them inside the line. Two twins beyond the list were added (n = 3, R = 1.0, b = 300; n = 1, R = 0.5, b = 0); they could only make the control harder to pass.

**D8. Added runs without a vote:** n = 2 and 2.5, asked for after n = 3 had given no usable time; two runs of n = 3 with the shock's heat kept. **Coarser cells to save time:** n = 3, R = 0.5 at b = 150 and 0, with the MACS masses, and all its faster starts use 25 kpc (R/20) in place of 17. The required one at b = 300 has 17.

**D9. One chain of runs was stopped by hand** at about 20:39. It was repeating runs that another chain had finished. No reading was lost.

**D10. Clock times in the heads of A3 and A4 are guesses.** A3 says "about 20:55", A4 "about 21:15". The commits are of 20:52:45 (cb2f526854) and 21:09:02 (8c460fcb99).

**D11. One chain was stopped at 21:07.** It was making the last repeats of n = 3 and held 16 GB of memory, so the whole computer slowed down. Nine faster repeats, one twin and six checks of n = 3 were not made; `cxc1_grade.out` lists them as "not run". n = 3 stays NOT EVALUABLE by the frozen page either way.

**D12. Faster starts for n = 1, R = 0.5 with heavy galaxies** (1.3 and 1.6 times) were added under rule 2 of amendment A2, because these runs had no usable time. One of them (b = 400, 1.6 times, chi2 25.6) is among the three that make A3 read CANNOT TELL.

**D13. The rows "with the law's pull"** raise the pull by 15 or 18 per cent and leave the mass on the lens map as it is. For the place of a peak that makes no difference. CXC2 does it more carefully.

**D14. The maps of the A3 and A4 runs (118 MB) are not in the repository.** The numbers of every moment of every run are in `runs3/*.json`; `cxc1_a3.py do NAME` makes the maps again.

**D15. The blind program was sent to CXC2's scenes** at 21:19, before it had finished CXC1's list, because the frozen measure of this lane no longer carries the word.
