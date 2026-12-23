# OPR7 departures and mishaps

Frozen criteria: 572d0751d6. Addendum A1: de8fd9bd31. None of these changes a gate line.

1. Equations: the symbolic simplification of the clock's own equation was too slow. It was replaced by an evaluation to 40 digits at 4 random points (residual 6e-173 relative), beside the frozen check by differences of the action.
2. G1(a): test points placed at multiples of the edge u1 are limited to u1 below 1e5, where round-off starts. The frozen range of u, 1e-8 to 1e3, is complete. A first run gave false failures because its running maximum started at 0; fixed.
3. G8 program, changed while its own static check failed and before any run through the switch: signed pull; start from the rest state of the discrete equations; pull at a shell taken from its own flux; finer grid; step 0.25 over the local ringing rate; 60 shells; the ringing test starts from a 3 per cent stretch, not 10. The static halo then stays put for 5 Gyr.
4. G6: a lens enters its own-halo term only through its mass, so that term is tabulated at 600 masses and read off for each lens. MK1's stored own-halo numbers come back to the printed digits. The neighbours' term contains no footing and is computed once per mu.
5. G6: an older copy of the own-halo run was still alive and overwrote the finished table with a partial one. It was stopped, and the whole table was computed again; the joins use the second table.
6. Order: G6 and G7 were computed before G3 and most of G5. Every gate was run on the whole grid whatever the others said, so the order cannot change the word.
7. The time budget was cut while G8 was waiting. What was not run is listed in RESULT.md.
8. The computer rebooted at 19:58 on 22 December and all scratch files were lost. Made before it, and read from this folder: G1, G2, G4 (18:10), the action check (18:18), G7 (18:47), the time program's check (18:36), G6 (19:39), G5 (19:53). Made after it: G3 (all of it, controls included), the joins, the sabotage run, everything of A1. No gate was cut off half-way: G3's grid had not written a result yet.
9. Rerun from nothing after the reboot: G7 (output identical) and the 48 own-halo points of G6 (compared in RESULT.md). The four points with neighbours, G1, G2, G4 and G5 were not rerun.
10. A1: its join, growth and G1/G2 runs were made after the reboot and after the frozen word was handed over. It has no sabotage run of its own.
