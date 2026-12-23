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
