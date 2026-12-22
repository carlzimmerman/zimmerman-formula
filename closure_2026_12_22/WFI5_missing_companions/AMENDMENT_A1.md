# WFI5 amendment A1: repairs after the first runs of the checks

2026-12-22. Committed before the all-target count (a1), any KiDS number, or any share of the simulation was read. What had been read: the outputs of the checks on made-up skies, and the companions of all hosts with WFI2's own settings (known before).

The first three runs of the checks failed (`wfi5_check_first.out`, `_second.out`, `_third.out`). Causes and repairs:

1. **Check 1, simulation.** Heavier neighbours without a redshift stayed in the simulated count; on the sky they can never be counted, because if they had a redshift the host would not be isolated. Now only simulated galaxies marked "measured" are counted, times 1 / 0.804. The check uses weights that do not know the galaxy's brightness, as WFI2 did; the reference keeps the weights that do (a bright target has a redshift more often: 0.96 against 0.93 when alone, 0.55 against 0.32 with 13 others within 100 arcsec).
2. **Check 2, a1.** (i) The table of shares had cells with few pairs and fell back on a mean over crowding, which gave companions in crowded places too large a share, by 4 per cent of the count. Now: a galaxy's own share (crowding, brightness) times a factor for separation and crowding, from all measured centres below 60 arcsec. (ii) Hosts with a brighter unmeasured target within 300 kpc are thrown out, and measured neighbours of nearly the host's star mass too, so neighbours like the host say nothing about misses. a1 now uses targets at least one magnitude fainter than the host, in both counts. Three made-up skies per case instead of one.
3. **Check 3.** A swapped redshift is within 1500 km/s of the old one in 15 per cent of cases by chance. Only swaps by more than 0.012 count.

Lines, words, zones, rows: unchanged. The errors of the number shares now also carry the size of what check 2 leaves with nothing planted.

Termination line: WFI5 A1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Added before the commit: check 4 (KiDS moved by 5 arcmin) also printed two numbers that do not depend on the move and so are already the real ones: DESI targets missing from KiDS (none near hosts) and DESI less KiDS brightness (+0.02 +- 0.01 mag inside 100 kpc). They were seen before the real run; no line was changed.
