# PKW2 departures (after CANDIDATES.md, 5a8b62ea1a)

1. **256^3 not run**, for time. The finest mesh is 128^3, so there are only two meshes. `run_all.sh 3` holds the runs.
2. **Fewer runs at 128^3:** seeds 2 and 3 only for m = 3 and J2; J1 and m = 4 with seed 1 only; m = 4 with J1 or J2 only on 64^3.
3. **Mesh windows** are spread by the 7-point heat flow, not exp(-s k^2/2) with the exact k, so that a smoothed density is never negative. Set before any run.
4. **Rounding noise:** in empty cells round a point mass c came out huge. Cells with c > 1.3 (impossible for positive matter) are set to zero. Found by the point-mass control, before any growth run.
5. **Point-mass control** moved from a 96 to a 128 mesh: at 8 cells the periodic images took 6 to 9 per cent of the pull and m = 4 missed the 8 per cent line.
6. **The peaked lump's collapse measure was changed after seeing it.** The rms size of the whole lump never fell to half in the standard run, so "z 0.00" meant "not reached". Now the inner half radius is followed. Old lines: `collapse_first_measure.out`. The balls are unchanged.
7. **Discs:** the 3-D sum for a disc of 3 kpc length was not done. The word uses the point mass, as frozen.
8. **Added:** `longwave.py` (post hoc in its sizes) for the question of many small clumps; k = 1 per Mpc in the gas table.
9. y = u(2e+e') has a hump near u = 0.14. On the mesh J1 and J2 use its rising side only; in `discs.py` both sides.
10. The first pass of `run_all.sh 1` ended with exit 127, probably because the script was edited while it ran; it was started again and ended with 0.
11. For about two minutes four processes ran instead of three.
