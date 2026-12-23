# ETM1 departures

Before = before any shift was computed.
1. **Before.** SDSS central speeds are moved to one physical aperture (5 kpc, power 0.066), because the gate's lenses are farther away than MaNGA's galaxies.
2. **Before.** The table's light is also freed of the Milky Way's dust; the paper's own column note says it is not. Touches route L only.
3. **Before.** KA3's value failed: +0.002 where DynPop has -0.103 (line 0.10). The slope passes (0.486 against 0.445). Wisconsin's masses + 0.20 are not DynPop's Salpeter scale: that scale is about 0.1 dex heavier. The spectra-based star masses of DynPop are not on disk (229 MB on Zenodo) and were not fetched.
4. **Before.** KA5b fails for late types as first written; see addendum A1.
5. **Before.** Addendum A1: route V, the gate's own lenses.

After = after the shifts were seen.
6. **After.** The direct routes G and K hold 49 to 63 early galaxies; they are given as their mean offset from the Wisconsin route on the same galaxies (coded before the run, written down here).
7. **After.** The words cannot bite in this lane: both error sums stand above the frozen line of 0.05 (0.166 for the seven ties, 0.052 / 0.051 for route V), so NOT DECIDED holds whatever the shift is. The sabotage moves the number by the planted amount but cannot change the word. The line is kept, not moved.
8. **After.** `etm1_after.py` (redshift slices, weighing by hand, where the shift comes from) was written after route V was read. It carries no word.
9. **After.** The gate is rerun at fixed steps (+0.20, 0.30, 0.37, 0.45, 0.53 for the law; +0.20, 0.37, 0.53 for form B and R24) and read off between them at S, S - e and S + e of both measurements, because each footing has its own S and the computer was full.
10. **After.** The computer restarted at 19:58 and the scratch folder was lost. The matching, sizes and route V were run again from the committed programs: `etm1_prep.out`, `etm1_v.out` and `etm1_v.json` came back the same, byte for byte.
11. **After.** Item 7 was half wrong. Sabotage (weighed masses times 10^-0.2) on the seven ties: S falls from +0.368 / +0.352 to +0.121 / +0.098, but the word stays NOT DECIDED, so the frozen sabotage does not bite. On route V: S falls from +0.391 / +0.375 to +0.158 / +0.137, the error goes to 0.049, and the word becomes SUPPORTED (fragile) on both footings, so there it bites. Route V's word hangs on 0.002 of its error; that is said on the page.
12. **After.** Runs added to steady the reading between steps: form B at +0.30 and +0.45, R24 at +0.30 and +0.391. No late-type row was run, because the late word is NOT DECIDED. The planted check of addendum A1 (each tie apart, KA5c) was added to `etm1_checks.py` only now; all other lines of its output came back the same.
