# BRC2 departures from CANDIDATES.md
2026-12-22. Every change, with when it was made. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Before any score
- **H is not monotone.** The plan did not foresee it. H peaks at 0.648 a0 near g_N/a0 4.7, falls to 0.405 near 305, rises to 0.513 near 1.9e4 and settles at a0/2.0854. `beside()` cuts each rising or falling stretch at its own root. Waves above 1e6 a0 are ironed out. The quick look flattened H instead; `sign.out` shows that this does not move the scores.
- The solution for H runs as one convolution (same check values, one last digit apart).
- Two checks were changed after they failed for reasons that were not the law's. The high end is read at 1e9 a0, because of the waves. The far check of T2 stops at 0.55 of its opening pull, not 0.8, and its test halo is 1.5e11 Msun, not 1.2e12.
- `solve` was stopped by its author and started again with the faster kernel. Nothing had been scored.
- `disc3d.py` was planned but written after the first program commit. It uses coarser cells (60 rings of 60 points, up to 9 layers), 6 radii per galaxy and balls from a quarter of the first radius (0.1 kpc at least) up.

## After the SPARC scores
- **Two galaxies added to the three-dimensional test**, UGC00634 and NGC3992. The planned rule for "a central hole" (inner V_gas |V_gas| below zero, more gas than stars) picks UGC05986 and UGC01281, whose holes are shallow. The added two have the largest balls with no peak at the centre among discs of low and high mass.
- **A fault in `disc3d.py`, found because it disagreed with the formula** at the innermost point (up to 0.14 dex). It gave each ring one mean height when it counted the matter in a ball, so balls thinner than the disc were empty. With every layer at its own height the two programs agree ball by ball to four figures. The faulty run was stopped after four galaxies and none of its numbers is quoted. Limit on the peaks counted: smallest curvature above 2e-3, distance below sqrt(s)/0.08.
- **Three information rows added:** the Sun and the curve with an answering halo (`mw.py`), the star clusters with the push from D struck out (`small.py`, form T12d), and `extra.py` (how much one galaxy carries, halos scaled up and down).
- The star clusters were run twice, with 140 and with 500 radii: least L 104.8 / 111.0 and 105.1 / 111.3 pc. The second is quoted.
- `sign.py` was added to test a sign in the quick look's `var2.py`.
- `BRC2.lean` was written last. The plan did not name it; the frozen criteria ask for it.

## Choices the plan left open
- Clusters and dwarfs: D's second factor is 1 (they are far denser than X times the mean) and they have no cold dark energy of their own.
- When the power 1/2 is varied, the exponent 3/2 of the second factor stays.
- `sparc_pulls.npz` (4.7 MB) is not committed. `sparc.py cache`, then `sparc.py solve`, write it.

## Housekeeping
Early scratch files of this lane lay in the shared scratch folder under names that lane BRC1 also used. Everything that came from them was run again from this folder. Whether a file of another lane was overwritten before that is not known.
