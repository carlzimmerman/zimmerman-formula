# Lead's check of SYN5's deciding number: CONFIRMED (NONE DOES, both footings)

Own code, written from the row table and the lane's report only; the lane's scripts were not opened. The rows themselves were NOT re-read from their sources.
Different on purpose: a simpler set of shared errors (one star-scale mode of 0.12 dex for galaxies, one of 0.06 for hot systems) in place of the lane's.

| case | best of ten, canonical / alt | p |
|---|---|---|
| lane | speed step, chi2 155 / 153 on 39 | 9e-16 / 2e-15 |
| my shared errors | speed step near 80 km/s, 152 / 152 on 39 | 2.8e-15 / 2.8e-15 |
| independent errors | speed step, 208 / 203 | 6e-25 / 6e-24 |
| every assumed 0.05 dex error tripled | speed step, 110 / 110 | 1e-8 / 1e-8 |
| no hosted systems | speed step, 79 / 80 on 31 | 4e-6 / 3e-6 |
| no hosted systems and errors tripled | speed step, 43 / 42 on 31 | 0.08 / 0.08 (passes) |

So the word on the full set is safe. For systems that are not inside a bigger host it rests on the assumed errors: triple those and a step in speed is allowed. That step
sits near 80 km/s and only separates the gas-rich diffuse discs from everything else; it is not the galaxy-to-group switch.

Control: with planted misses proportional to the hot-gas fraction the same code finds an acceptable description at once (`check5_MUTATE.out`).
The extra-mass table at the end of `check5.out` is post hoc and sets nothing; rows measured at R500 share a density by definition.
